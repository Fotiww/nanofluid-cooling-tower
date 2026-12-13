"""
Fix 3 (main comments #3 and #7): loading scenarios as assumed bounds, and parametric
sweeps of system COP.

#3  c is only known at 0 and 0.15 wt%. Above 0.15 wt% two assumed bounds:
    lower : c, n stay at the 0.15 wt% published values (Sharif) (no further gain)
    upper : c follows the shape of the conductivity curve (Sahin Fig. 4c), scaled to
            pass through the 0.15 wt% value; this is optimistic, the air side controls
    below 0.15 wt% both use linear interpolation between the two measured points
#7  COP_sys vs loading, T_wb, L/G and load, for water and nanofluid (Kuwait base point),
    plus a T_db check at the Kuwait wet-bulb
"""
import numpy as np
import matplotlib.pyplot as plt
import fix2_system_cop as f2
from fix1_refit_cn import CN_MAIN
from wt_sweep import sat, a_fit, w0_fit, max_stable_loading

c_w, n_w = CN_MAIN["water"]
c_nf, n_nf = CN_MAIN["Fe3O4 0.15%"]
w_ref = 0.15
_kw = f2.climates["Kuwait design"]       # T_db is a placeholder there until checked in ASHRAE
base = dict(T_wb=_kw["T_wb"], T_db=_kw["T_db"], LG=1.25, Q_L=2.0)     # Kuwait design point


def c_n(w, bound):
    f_lin = min(w / w_ref, 1.0)
    if w <= w_ref or bound == "lower":
        f = f_lin
    else:
        f = sat(w, a_fit, w0_fit) / sat(w_ref, a_fit, w0_fit)
    return c_w + f * (c_nf - c_w), n_w + f_lin * (n_nf - n_w)


def run(w, bound="lower", T_wb=base["T_wb"], T_db=base["T_db"], LG=base["LG"], Q_L=base["Q_L"]):
    f2.m_w = LG * f2.m_a
    f2.Q_dot_L = Q_L
    try:
        return f2.coupled(*c_n(w, bound), w, T_wb, T_db)
    except Exception:
        return None     # no solution (e.g. tower too small for the load)


def series(xs, key, w, bound="lower"):
    out = []
    for x in xs:
        r = run(w, bound, **{key: x})
        out.append(np.nan if r is None else r["COP_sys"])
    return np.array(out)


cases = [("water", 0.0, "lower", "#1f5fa8", "-"),
         ("Fe$_3$O$_4$ 0.15 wt%", 0.15, "lower", "#d62728", "-"),
         ("0.2 wt%, upper bound", 0.20, "upper", "#d62728", "--")]

if __name__ == "__main__":
    w_stable = max_stable_loading(6)

    # 1. loading with the two bounds
    ws = np.linspace(0, 0.5, 11)
    print(f"Kuwait base point: T_wb {base['T_wb']} C, T_db {base['T_db']} C, L/G {base['LG']}, Q_L {base['Q_L']} kW")
    print("\nloading bounds (COP_sys)")
    print("  wt%    c_lower  c_upper  COP_sys lower  COP_sys upper")
    load_res = {b: [run(w, b) for w in ws] for b in ("lower", "upper")}
    for i, w in enumerate(ws):
        lo, up = load_res["lower"][i], load_res["upper"][i]
        print(f"  {w:4.2f}   {c_n(w, 'lower')[0]:5.3f}    {c_n(w, 'upper')[0]:5.3f}    "
              f"{lo['COP_sys']:5.2f}          {up['COP_sys']:5.2f}")
    print(f"  stable at pH 6 up to {w_stable:.3f} wt%")

    # 2-4. sweeps
    sweeps = {
        "T_wb": (np.linspace(18, 32, 8), "inlet wet-bulb T$_{wb}$ [°C]"),
        "LG": (np.linspace(0.625, 1.875, 6), "L/G (measured range)"),
        "Q_L": (np.linspace(1.0, 3.5, 6), "cooling load Q$_L$ [kW]"),
    }
    sweep_res = {}
    for key, (xs, _) in sweeps.items():
        sweep_res[key] = {name: series(xs, key, w, b) for name, w, b, _, _ in cases}
        print(f"\nCOP_sys vs {key}")
        print("  " + key.ljust(6) + "".join(f"{n.replace('$_', '').replace('$', ''):>24s}" for n, *_ in cases)
              + "   gain 0.15 wt%")
        for i, x in enumerate(xs):
            v = [sweep_res[key][n][i] for n, *_ in cases]
            print(f"  {x:5.2f} " + "".join(f"{y:24.2f}" for y in v) + f"   {100 * (v[1] / v[0] - 1):+5.1f}%")

    # T_db check at the Kuwait wet-bulb
    print("\nT_db check at T_wb = 28.9 C (water / 0.15 wt%)")
    print("  T_db   T_w,o        COP_sys      evap [g/s]")
    for T_db in [32, 36, 40, 45, 48]:
        rw, rn = run(0.0, T_db=T_db), run(0.15, T_db=T_db)
        print(f"  {T_db:4.0f}  {rw['T_w_o']:5.1f}/{rn['T_w_o']:5.1f}  {rw['COP_sys']:4.2f}/{rn['COP_sys']:4.2f}"
              f"    {rw['m_evap'] * 1000:4.2f}/{rn['m_evap'] * 1000:4.2f}")

    # figure, 2 x 2
    plt.rcParams.update({"font.size": 12})
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
    ax = ax.ravel()
    lo = [r["COP_sys"] for r in load_res["lower"]]
    up = [r["COP_sys"] for r in load_res["upper"]]
    ax[0].fill_between(ws, lo, up, color="#d62728", alpha=0.15, label="between assumed bounds")
    ax[0].plot(ws, lo, color="#d62728", label="lower bound (c fixed above 0.15 wt%)")
    ax[0].plot(ws, up, color="#d62728", ls="--", label="upper bound (conductivity shape)")
    ax[0].axvline(w_ref, color="grey", ls=":", lw=1)
    ax[0].axvspan(w_stable, 0.5, color="grey", alpha=0.12)
    ax[0].text(w_stable + 0.01, 0.5 * (min(lo) + max(up)), "unstable at pH 6", fontsize=10, color="#555")
    ax[0].set_xlabel("Fe$_3$O$_4$ loading [wt%]")
    ax[0].legend(frameon=False, fontsize=9, loc="lower right")
    ax[0].set_title("(a) loading", fontsize=12)
    titles = {"T_wb": "wet-bulb temperature", "LG": "water-to-air ratio", "Q_L": "cooling load"}
    for a, (key, (xs, label)), tag in zip(ax[1:], sweeps.items(), "bcd"):
        for name, w, b, col, ls in cases:
            a.plot(xs, sweep_res[key][name], color=col, ls=ls, marker="o", ms=4, label=name)
        a.set_xlabel(label)
        a.set_title(f"({tag}) {titles[key]}", fontsize=12)
    ax[1].axvline(base["T_wb"], color="grey", ls=":", lw=1)
    for a in ax:
        a.set_ylabel("system COP")
        a.spines[["top", "right"]].set_visible(False)
    h, l = ax[1].get_legend_handles_labels()
    l = ["water", "Fe$_3$O$_4$ 0.15 wt% (also the 0.2 wt% lower bound)", "Fe$_3$O$_4$ 0.2 wt%, upper bound"]
    fig.legend(h, l, loc="upper center", ncol=3, frameon=False, fontsize=11, title="panels (b)-(d):",
               title_fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig("cop_sweeps.png", dpi=300)