# SUPERSEDED by fix2_system_cop.py (5 C evaporator, pressure-ratio eta_s, fan + pump power,
# fixed-load evaporation). Kept for reference only; do not report numbers from this file.
"""
Cooling tower coupled to a simple vapour-compression chiller.

The condenser heats the water from T_w,o to T_w,i; the tower cools it back.
T_w,i is not fixed: it is solved so that the heat the condenser rejects equals
the heat the tower removes. A better tower gives a lower T_w,i, a lower
condensing temperature and a higher COP.
"""
import numpy as np
from scipy.optimize import brentq
from CoolProp.CoolProp import PropsSI
from braun_sharif_c2 import braun, cp_nanofluid, m_a
from wt_sweep import c_n

# chiller inputs
fluid = "R134a"
Q_dot_L = 2.0        # kW, cooling load
T_room = 20.0        # C
DELTAT_EVAP = 10.0   # K, room air minus evaporating temperature
DELTAT_SH = 5.0      # K, superheat
eta_s = 0.75         # compressor isentropic efficiency
DELTAT_pinch = 5.0   # K

# tower operating point (Sharif, L/G = 1.25)
m_w = 4 / 60         # kg/s

climates = {
    "Sharif lab":   dict(T_wb=19.1, T_db=19.1 + 8),
    "Kuwait design": dict(T_wb=28.0, T_db=28.0 + 8),        #assuming our c,n values carry over to this climate, which is outside the range of the data
}

cases = {
    "0 wt% (water)":        dict(w=0.0,  scenario="linear"),
    "0.15 wt% (Sharif)":    dict(w=0.15, scenario="linear"),
    "0.2 wt% linear":       dict(w=0.2,  scenario="linear"),        #im doing a linear + saturating to get a range for COP
    "0.2 wt% saturating":   dict(w=0.2,  scenario="saturating"),
}


def cycle(T_cond):
    """simple vapour-compression cycle. Returns COP, compressor power and condenser heat [kW]."""
    T_evap = T_room - DELTAT_EVAP
    P_low = PropsSI("P", "T", T_evap + 273.15, "Q", 1, fluid)
    P_high = PropsSI("P", "T", T_cond + 273.15, "Q", 0, fluid)

    T1 = T_evap + DELTAT_SH + 273.15
    h1 = PropsSI("H", "T", T1, "P", P_low, fluid) / 1000
    s1 = PropsSI("S", "T", T1, "P", P_low, fluid)
    h2s = PropsSI("H", "P", P_high, "S", s1, fluid) / 1000
    h2 = h1 + (h2s - h1) / eta_s
    h3 = PropsSI("H", "T", T_cond + 273.15, "Q", 0, fluid) / 1000
    h4 = h3

    m_dot = Q_dot_L / (h1 - h4)
    W_dot = m_dot * (h2 - h1)
    Q_dot_H = m_dot * (h2 - h3)
    return dict(COP=Q_dot_L / W_dot, W_dot=W_dot, Q_dot_H=Q_dot_H, m_dot=m_dot)


def coupled(c, n, cp_w, T_wb, T_db):
    """solve T_w,i so that condenser heat = heat picked up by the condenser water."""
    def residual(T_w_i):
        tower = braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w)
        Q_water = m_w * cp_w * (T_w_i - tower["T_w_o"])
        return Q_water - cycle(T_w_i + DELTAT_pinch)["Q_dot_H"]

    lo = T_db + 0.5
    hi = lo
    while residual(hi) < 0:   # step up until the tower rejects enough heat
        lo = hi
        hi += 2
    T_w_i = brentq(residual, lo, hi)

    tower = braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w)
    T_cond = T_w_i + DELTAT_pinch
    out = cycle(T_cond)
    out.update(T_w_i=T_w_i, T_w_o=tower["T_w_o"], T_cond=T_cond,
               efficiency=tower["efficiency"], approach=tower["approach"])
    return out


if __name__ == "__main__":
    results = {}
    for clim, amb in climates.items():
        print(f"\n{clim}: T_wb = {amb['T_wb']} C, Q_L = {Q_dot_L} kW, {fluid}")
        print("  case                  c      T_w,o   T_w,i   T_cond   W_comp [kW]   COP    dCOP")
        base = None
        results[clim] = {}
        for name, cs in cases.items():
            c, n = c_n(cs["w"], cs["scenario"])
            r = coupled(c, n, cp_nanofluid(cs["w"] / 100), amb["T_wb"], amb["T_db"])
            if base is None:
                base = r["COP"]
            results[clim][name] = r
            print(f"  {name:20s}  {c:5.3f}  {r['T_w_o']:6.2f}  {r['T_w_i']:6.2f}  {r['T_cond']:6.2f}"
                  f"    {r['W_dot']:6.3f}      {r['COP']:5.3f}  {(r['COP'] / base - 1) * 100:+5.1f}%")

    # COP figure: grouped bars, one group per climate
    import matplotlib.pyplot as plt
    names = list(cases)
    colors = ["#9e9e9e", "#1f5fa8", "#e07b00", "#7b3fa0"]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    x = np.arange(len(climates))
    width = 0.2
    for i, (name, col) in enumerate(zip(names, colors)):
        cops = [results[clim][name]["COP"] for clim in climates]
        bars = ax.bar(x + (i - 1.5) * width, cops, width * 0.95, color=col, label=name)
        for b, clim in zip(bars, climates):
            gain = (results[clim][name]["COP"] / results[clim][names[0]]["COP"] - 1) * 100
            
    ax.set_xticks(x, [f"{clim}\n(T$_{{wb}}$ = {climates[clim]['T_wb']} °C)" for clim in climates])
    ax.set_ylabel("chiller COP")
    ax.set_ylim(0, 1.3 * max(r["COP"] for res in results.values() for r in res.values()))
    ax.legend(frameon=False, fontsize=8, loc="upper center", ncol=2)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("cop.png", dpi=300)