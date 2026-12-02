"""
Collect all results into one Excel workbook, one sheet per analysis.
"""
import numpy as np
import pandas as pd
from braun_sharif_c2 import braun, cp_nanofluid, fluids, m_w_list, m_a, T_w_i, T_db, T_wb
from wt_sweep import run, w_list, zeta_abs, max_stable_loading, c_n, a_fit, w0_fit, c_w, n_w, n_nf
from chiller_loop import coupled, cases, climates

# 1. validation against Sharif
rows = []
for name, f in fluids.items():
    cp = cp_nanofluid(f["w_np"])
    for m_w, T_meas in zip(m_w_list, f["T_meas"]):
        r = braun(m_w, m_a, T_w_i, T_db, T_wb, f["c"], f["n"], cp)
        rows.append({"fluid": name, "L/G": m_w / m_a, "NTU": r["NTU"],
                     "T_w,o model [C]": r["T_w_o"], "T_w,o measured [C]": T_meas,
                     "error [C]": r["T_w_o"] - T_meas, "efficiency": r["efficiency"],
                     "Q [kW]": r["Q"], "evaporation [g/s]": r["m_evap"] * 1000,
                     "RH_a,o": r["RH_a_o"]})
validation = pd.DataFrame(rows)

# 2. loading sweep with caps
rows = []
for scenario in ["linear", "saturating"]:
    Q0 = run(0, scenario)["Q"]
    for w in w_list:
        r = run(w, scenario)
        rows.append({"scenario": scenario, "loading [wt%]": w, "c": r["c"], "n": r["n"],
                     "efficiency": r["eps"], "T_w,o [C]": r["T_w_o"],
                     "extra Q [W]": (r["Q"] - Q0) * 1000, "viscosity ratio": r["mu_ratio"],
                     "PER": r["per"], "extra pump power, turbulent [W]": r["dP_turb"],
                     "extra pump power, laminar [W]": r["dP_lam"],
                     "|zeta| pH 6 [mV]": zeta_abs(w, 6), "|zeta| pH 8 [mV]": zeta_abs(w, 8)})
sweep = pd.DataFrame(rows)
limits = pd.DataFrame({"pH": [6, 8], "max stable loading [wt%]": [max_stable_loading(6), max_stable_loading(8)]})
fit = pd.DataFrame({"parameter": ["a [%]", "w0 [wt%]"], "value": [a_fit, w0_fit],
                    "note": ["conductivity enhancement = a (1 - exp(-w / w0)), fitted to Sahin Fig. 4c", ""]})

# c-n sensitivity indices (same ranges and method as sensitivity_cn.py)
c_lit, n_lit = (0.3, 4.0), (-1.1, -0.1)
LG_list = [0.625, 1.25, 1.875]
cp_s = cp_nanofluid(0.0015)


def indices(c_box, n_box, LG, npts=31):
    cs = np.linspace(*c_box, npts)
    ns = np.linspace(*n_box, npts)
    E = np.array([[braun(LG * m_a, m_a, T_w_i, T_db, T_wb, c, n, cp_s)["efficiency"] for c in cs] for n in ns])
    var = E.var()
    return E.mean(axis=0).var() / var, E.mean(axis=1).var() / var


boxes = {"literature": (c_lit, n_lit)}
for pH in (6, 8):
    w_max = max_stable_loading(pH)
    c_max = max(c_n(w_max, s)[0] for s in ["linear", "saturating"])
    boxes[f"cap box pH {pH}"] = ((c_w, c_max), (n_w, n_nf))

rows = []
for box, (cb, nb) in boxes.items():
    for LG in LG_list:
        S_c, S_n = indices(cb, nb, LG)
        rows.append({"box": box, "c from": cb[0], "c to": cb[1], "n from": nb[0], "n to": nb[1],
                     "L/G": LG, "S_c": S_c, "S_n": S_n, "interaction": 1 - S_c - S_n})
sens = pd.DataFrame(rows)

# 3. chiller COP
rows = []
for clim, amb in climates.items():
    base = None
    for name, cs in cases.items():
        c, n = c_n(cs["w"], cs["scenario"])
        r = coupled(c, n, cp_nanofluid(cs["w"] / 100), amb["T_wb"], amb["T_db"])
        base = base or r["COP"]
        rows.append({"climate": clim, "T_wb [C]": amb["T_wb"], "case": name, "c": c,
                     "T_w,o [C]": r["T_w_o"], "T_w,i [C]": r["T_w_i"], "T_cond [C]": r["T_cond"],
                     "W_comp [kW]": r["W_dot"], "COP": r["COP"],
                     "COP change [%]": (r["COP"] / base - 1) * 100})
cop = pd.DataFrame(rows)

with pd.ExcelWriter("results.xlsx") as xl:
    validation.to_excel(xl, sheet_name="validation", index=False)
    sweep.to_excel(xl, sheet_name="loading sweep", index=False)
    limits.to_excel(xl, sheet_name="stability limits", index=False)
    fit.to_excel(xl, sheet_name="saturating fit", index=False)
    sens.to_excel(xl, sheet_name="sensitivity indices", index=False)
    cop.to_excel(xl, sheet_name="chiller COP", index=False)

print("saved results.xlsx")