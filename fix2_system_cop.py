"""
Fix 2 (main comments #4, #5 and the chiller-basis comments): tower coupled to a
water chiller, system COP, pressure-ratio-dependent compressor efficiency.

Changes from chiller_loop.py:
- chilled-water basis: T_evap = 5 C (chilled water 12/7 C) instead of a 20 C room
- eta_s depends on the pressure ratio (Brunin et al., 1997) instead of a constant 75%
- COP_sys includes the tower fan and pump power
- c, n: Sharif's published values (CN_MAIN in fix1_refit_cn.py); the refit is one side-check row
- Kuwait point: 0.4% evaporation wet-bulb at Kuwait Intl
- at a fixed load, Q_cond is set by the chiller: heat rejected, evaporation and make-up
  water come out of the coupled solution, not a fixed 37 C inlet
- extra pump power from the nanofluid compared with the compressor power saved
- P-h diagram (states 1-4) and dCOP/dT_cond for the discussion
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from CoolProp.CoolProp import PropsSI
from braun_sharif_c2 import braun, cp_nanofluid, m_a
from wt_sweep import mu_sahin
from fix1_refit_cn import CN_MAIN, CN_REFIT

# chiller inputs
R = "R134a"
Q_dot_L = 2.0          # kW, cooling load on Sharif's lab tower
T_evap = 5.0           # C, chilled water 12/7 C
DELTAT_SH = 5.0        # K, superheat
DELTAT_pinch = 5.0     # K, condensing temperature above tower inlet water

# tower electrical inputs, Sharif Table 1
W_pump = 0.078         # kW, pump rating (upper bound, includes the static head)
W_fan = 2 * 220 * 0.12 / 1000   # kW, two fans, 220 V x 0.12 A each
m_w = 4 / 60           # kg/s, L/G = 1.25

# make-up water
CoC = 4                # cycles of concentration
drift_frac = 1e-5      # drift as a fraction of circulating water (0.001%)

climates = {
    "Sharif lab": dict(T_wb=19.1, T_db=19.1 + 8),     # lab T_db not reported, T_w,o insensitive to it
    # 0.4% evaporation WB, Kuwait Intl (OKBK).
    # PLACEHOLDER: T_db = 45.0 C is not yet confirmed. Replace it with the mean coincident
    # dry-bulb (MCDB) for this wet-bulb from the ASHRAE Handbook - Fundamentals climatic
    # design tables, and cite the edition and table. T_wb = 28.9 C should be checked there too.
    "Kuwait design": dict(T_wb=28.9, T_db=45.0),
}

cases = {
    "water":                 dict(w=0.0,  cn=CN_MAIN["water"]),
    "Fe3O4 0.15%":           dict(w=0.15, cn=CN_MAIN["Fe3O4 0.15%"]),
    "Fe3O4 0.15% (refit)":   dict(w=0.15, cn=CN_REFIT["Fe3O4 0.15%"]),   # side check only
}


def eta_s(rp):
    """isentropic efficiency vs pressure ratio, Brunin et al. (1997)."""
    return 0.85 - 0.046667 * rp


def cycle(T_cond):
    P_low = PropsSI("P", "T", T_evap + 273.15, "Q", 1, R)
    P_high = PropsSI("P", "T", T_cond + 273.15, "Q", 0, R)
    rp = P_high / P_low
    T = [0] * 5
    h = [0] * 5
    T[1] = T_evap + DELTAT_SH                                       # state 1: comp inlet
    h[1] = PropsSI("H", "T", T[1] + 273.15, "P", P_low, R) / 1000
    s1 = PropsSI("S", "T", T[1] + 273.15, "P", P_low, R)
    h2s = PropsSI("H", "P", P_high, "S", s1, R) / 1000
    h[2] = h[1] + (h2s - h[1]) / eta_s(rp)                          # state 2: comp exit
    T[2] = PropsSI("T", "P", P_high, "H", h[2] * 1000, R) - 273.15
    h[3] = PropsSI("H", "T", T_cond + 273.15, "Q", 0, R) / 1000     # state 3: cond exit
    T[3] = T_cond
    h[4] = h[3]                                                     # state 4: evap inlet
    T[4] = T_evap
    m_dot = Q_dot_L / (h[1] - h[4])
    W_comp = m_dot * (h[2] - h[1])
    return dict(W_comp=W_comp, Q_dot_H=m_dot * (h[2] - h[3]), COP=Q_dot_L / W_comp, rp=rp,
                eta_s=eta_s(rp), m_dot=m_dot, h=h, T=T, P=(P_low, P_high))


def dW_pump_nf(w, T_mean):
    """extra pump power from viscosity [kW], turbulent and laminar bounds on the 78 W rating."""
    mu_r = mu_sahin(T_mean, w) / mu_sahin(T_mean, 0)
    return W_pump * (mu_r ** 0.25 - 1), W_pump * (mu_r - 1)


def coupled(c, n, w, T_wb, T_db):
    """T_w,i such that the heat the tower removes equals the condenser heat."""
    cp_w = cp_nanofluid(w / 100)

    def residual(T_w_i):
        tower = braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w)
        return m_w * cp_w * (T_w_i - tower["T_w_o"]) - cycle(T_w_i + DELTAT_pinch)["Q_dot_H"]

    lo = T_wb + 1.0
    hi = lo + 2
    while residual(hi) < 0:
        lo, hi = hi, hi + 2
    T_w_i = brentq(residual, lo, hi)
    tower = braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w)
    out = cycle(T_w_i + DELTAT_pinch)
    m_B = tower["m_evap"] / (CoC - 1)
    m_D = drift_frac * m_w
    dWp = dW_pump_nf(w, 0.5 * (T_w_i + tower["T_w_o"])) if w > 0 else (0.0, 0.0)
    W_sys = out["W_comp"] + W_fan + W_pump + dWp[1]       # laminar bound, the larger one
    out.update(T_w_i=T_w_i, T_w_o=tower["T_w_o"], T_cond=T_w_i + DELTAT_pinch,
               approach=tower["approach"], efficiency=tower["efficiency"],
               m_evap=tower["m_evap"], m_B=m_B, m_D=m_D, m_makeup=tower["m_evap"] + m_B + m_D,
               dW_pump=dWp, W_sys=W_sys, COP_sys=Q_dot_L / W_sys)
    return out


if __name__ == "__main__":
    results = {}
    for clim, amb in climates.items():
        print(f"\n{clim}: T_wb = {amb['T_wb']} C, T_db = {amb['T_db']} C, Q_L = {Q_dot_L} kW, "
              f"T_evap = {T_evap} C, {R}")
        print("  case                  T_w,o  T_w,i  approach  T_cond  rp    eta_s  W_comp[W]  Q_cond[W]  "
              "COP   COP_sys  evap[g/s]  make-up[g/s]")
        results[clim] = {}
        for name, cs in cases.items():
            r = coupled(*cs["cn"], cs["w"], amb["T_wb"], amb["T_db"])
            results[clim][name] = r
            print(f"  {name:20s}  {r['T_w_o']:5.1f}  {r['T_w_i']:5.1f}  {r['approach']:5.1f}     "
                  f"{r['T_cond']:5.1f}  {r['rp']:4.2f}  {r['eta_s']:4.2f}   {r['W_comp'] * 1000:5.0f}      "
                  f"{r['Q_dot_H'] * 1000:5.0f}     {r['COP']:4.2f}  {r['COP_sys']:4.2f}     "
                  f"{r['m_evap'] * 1000:4.2f}       {r['m_makeup'] * 1000:4.2f}")

        base = results[clim]["water"]
        print(f"  fan {W_fan * 1000:.0f} W, pump {W_pump * 1000:.0f} W (both fluids)")
        for name in list(cases)[1:]:
            r = results[clim][name]
            print(f"  {name}: COP {100 * (r['COP'] / base['COP'] - 1):+.0f}%, "
                  f"COP_sys {100 * (r['COP_sys'] / base['COP_sys'] - 1):+.0f}%, "
                  f"compressor power saved {1000 * (base['W_comp'] - r['W_comp']):.0f} W vs "
                  f"extra pump power {1000 * r['dW_pump'][0]:.2f}-{1000 * r['dW_pump'][1]:.2f} W, "
                  f"heat rejected {100 * (r['Q_dot_H'] / base['Q_dot_H'] - 1):+.1f}%, "
                  f"make-up water {100 * (r['m_makeup'] / base['m_makeup'] - 1):+.1f}%")

        # COP gain per K of condensing temperature, for comparison with literature
        Tc = base["T_cond"]
        dcop = (cycle(Tc - 0.5)["COP"] - cycle(Tc + 0.5)["COP"]) / base["COP"] * 100
        print(f"  dCOP/dT_cond at {Tc:.1f} C: {dcop:.1f} % per K")

    # P-h diagram, Kuwait design, water vs nanofluid
    plt.rcParams.update({"font.size": 12})
    Tsat = np.linspace(253.15, PropsSI("Tcrit", R) - 0.01, 300)
    hl = [PropsSI("H", "T", T, "Q", 0, R) / 1000 for T in Tsat]
    hv = [PropsSI("H", "T", T, "Q", 1, R) / 1000 for T in Tsat]
    Ps = [PropsSI("P", "T", T, "Q", 0, R) / 1000 for T in Tsat]
    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    ax.plot(hl + hv[::-1], Ps + Ps[::-1], color="k", lw=1)
    for (name, col, dy) in [("water", "#1f5fa8", 6), ("Fe3O4 0.15%", "#d62728", -16)]:
        r = results["Kuwait design"][name]
        P_low, P_high = [p / 1000 for p in r["P"]]
        h = r["h"]
        hh = [h[1], h[2], h[3], h[4], h[1]]
        pp = [P_low, P_high, P_high, P_low, P_low]
        ax.plot(hh, pp, "-o", color=col, ms=5, label=f"{name}, T$_{{cond}}$ = {r['T_cond']:.1f} °C")
        for i, (hi, pi) in enumerate(zip(hh[:4], pp[:4])):
            ax.annotate(str(i + 1), (hi, pi), xytext=(6, dy), textcoords="offset points",
                        color=col, fontsize=11)
    ax.set_yscale("log")
    ax.set_xlabel("specific enthalpy h [kJ/kg]")
    ax.set_ylabel("pressure P [kPa]")
    ax.set_xlim(180, 480)
    ax.set_ylim(150, 5000)
    ax.legend(frameon=False, fontsize=10, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("ph_diagram.png", dpi=300)