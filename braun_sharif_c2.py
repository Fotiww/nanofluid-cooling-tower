"""
Braun (1989) effectiveness-NTU model of a counterflow wet cooling tower,
applied to the C2 (splash) packing of Nakhaee Sharif et al. (2025).
Working fluids: water and Fe3O4/water nanofluid at 0.15 wt%.
The nanoparticles only enter through c, n and cp. Braun's model has no slot for conductivity or viscosity
Assumptions:
1- Le =1
2- C_s is a straight-line average of the saturation curve between T_w,i and T_w,o. This becomes less accurate as the range (T_w,i - T_w,o) grows.
3-Uniform water distribution, no drift losses, steady state
"""
import numpy as np
from scipy.optimize import brentq
from CoolProp.HumidAirProp import HAPropsSI
import matplotlib.pyplot as plt

#moist air properties
P = 101325  # Pa

def w_sat(T):
    """Humidity ratio of saturated air [kg/kg dry air], T in C."""
    return HAPropsSI("W", "T", T + 273.15, "P", P, "R", 1.0)


def h_air(T, w):
    """Enthalpy of moist air [kJ/kg dry air]."""
    return HAPropsSI("H", "T", T + 273.15, "P", P, "W", w) / 1000


def h_sat(T):
    return HAPropsSI("H", "T", T + 273.15, "P", P, "R", 1.0) / 1000


def w_from_wetbulb(T_db, T_wb):
    return HAPropsSI("W", "T", T_db + 273.15, "B", T_wb + 273.15, "P", P)


def rel_humidity(T, w):
    return HAPropsSI("R", "T", T + 273.15, "P", P, "W", w)


def T_from_hw(h, w):
    """dry-bulb temperature from enthalpy and humidity ratio [C]."""
    return HAPropsSI("T", "H", h * 1000, "P", P, "W", w) - 273.15


def T_from_h_sat(h):
    """Temperature of saturated air with enthalpy h."""
    return brentq(lambda T: h_sat(T) - h, -20, 90)


#nanofluid specific heat + deionized water as base fluid

def cp_nanofluid(w_np, rho_p=5100, cp_p=0.670, rho_bf=997, cp_bf=4.179):
    """mixture specific heat [kJ/kg K] from mass fraction w_np (Sharif Tables 4 and 5)."""
    phi = (w_np / rho_p) / (w_np / rho_p + (1 - w_np) / rho_bf)
    rho_nf = (1 - phi) * rho_bf + phi * rho_p
    return ((1 - phi) * rho_bf * cp_bf + phi * rho_p * cp_p) / rho_nf


#Braun';s model

def counterflow_eps(NTU, m):
    """Counterflow effectiveness, no overflow for large NTU."""
    if abs(1 - m) < 1e-9:
        return NTU / (1 + NTU)
    if m < 1:
        x = np.exp(-NTU * (1 - m))
        return (1 - x) / (1 - m * x)
    y = np.exp(-NTU * (m - 1))
    return (1 - y) / (m - y)


def braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w):
    """
    m_w, m_a in kg/s, temperatures in C.
    c, n in Braun's form NTU = c (m_w/m_a)^(1+n), with n negative.
    Returns a dict of outputs.
    """
    NTU = c * (m_w / m_a) ** (1 + n)
    w_a_i = w_from_wetbulb(T_db, T_wb)
    h_a_i = h_air(T_db, w_a_i)
    h_sw_i = h_sat(T_w_i)

    def solve_for(T_w_o):
        C_s = (h_sw_i - h_sat(T_w_o)) / (T_w_i - T_w_o)
        m_star = m_a * C_s / (m_w * cp_w)
        eps_a = counterflow_eps(NTU, m_star)            # Braun's air-side effectiveness
        Q = eps_a * m_a * (h_sw_i - h_a_i)
        h_a_o = h_a_i + Q / m_a

        # outlet humidity from the effective saturation state
        h_s_e = h_a_i + (h_a_o - h_a_i) / (1 - np.exp(-NTU))
        w_s_e = w_sat(T_from_h_sat(h_s_e))
        w_a_o = w_s_e + (w_a_i - w_s_e) * np.exp(-NTU)
        m_evap = m_a * (w_a_o - w_a_i)

        T_new = (m_w * cp_w * T_w_i - Q) / ((m_w - m_evap) * cp_w)
        return T_new, dict(NTU=NTU, eps_a=eps_a, Q=Q, m_evap=m_evap, w_a_o=w_a_o, h_a_o=h_a_o)

    T_w_o = brentq(lambda T: solve_for(T)[0] - T, T_wb + 1e-6, T_w_i - 1e-8)
    out = solve_for(T_w_o)[1]
    out["T_w_o"] = T_w_o
    out["range"] = T_w_i - T_w_o
    out["approach"] = T_w_o - T_wb
    out["efficiency"] = (T_w_i - T_w_o) / (T_w_i - T_wb)        # Sharif's thermal efficiency
    out["T_a_o"] = T_from_hw(out["h_a_o"], out["w_a_o"])
    out["RH_a_o"] = rel_humidity(out["T_a_o"], out["w_a_o"])
    return out


#Applying Sharif test conditions, packing C2

T_w_i = 37.0                                #Sharif's Table 2
T_wb = 19.1                                 #back-calculated from their Figs 14 and 16, ε = (T_w,i − T_w,o) / (T_w,i − T_wb),ε=0.63 and T_w,o= 25.5 approx.
T_db = T_wb + 8                             # assumed; T_w_o changes by < 0.05 C for offsets of 5 to 10 K
m_a = 3.2 / 60                              #kg/s Sharif's Table 2
m_w_list = np.array([2, 3, 4, 5, 6]) / 60   #kg/s Sharif's Table 2

# from sharif's Table 7 lists Me = c (L/G)^(-n)
fluids = {
    "water":        dict(c=0.8682, n=-0.4433, w_np=0.0,
                         T_meas=[27.3, 28.5, 29.3, 29.6, 30.8]),        # T_meas: outlet water temperatures read from Sharif Fig. 14
    "Fe3O4 0.15%":  dict(c=2.1533, n=-0.2505, w_np=0.0015,
                         T_meas=[23.7, 24.4, 25.0, 25.5, 26.3]),        # T_meas: outlet water temperatures read from Sharif Fig. 14
}

#validation block
if __name__ == "__main__":
    for name, f in fluids.items():
        cp_w = cp_nanofluid(f["w_np"])
        print(f"\n{name}   c = {f['c']}, n = {f['n']}, cp = {cp_w:.4f} kJ/kg K")
        print("  L/G    NTU    T_w,o   meas   error   eff     Q [kW]   evap [g/s]   RH_a,o")
        errors = []
        for m_w, T_meas in zip(m_w_list, f["T_meas"]):
            r = braun(m_w, m_a, T_w_i, T_db, T_wb, f["c"], f["n"], cp_w)
            err = r["T_w_o"] - T_meas
            errors.append(err)
            print(f"  {m_w / m_a:4.2f}  {r['NTU']:5.3f}  {r['T_w_o']:6.2f}  {T_meas:5.1f}  "
                  f"{err:+5.2f}  {r['efficiency']:5.3f}  {r['Q']:6.3f}   {r['m_evap'] * 1000:6.3f}      {r['RH_a_o']:5.3f}")
        print(f"  RMSE = {np.sqrt(np.mean(np.square(errors))):.2f} C")
        LG = m_w_list / m_a
        LG_fine = np.linspace(LG.min(), LG.max(), 40)
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        for (name, f), col in zip(fluids.items(), ["#1f5fa8", "#d62728"]):
            cp_w = cp_nanofluid(f["w_np"])
            T_model = [braun(L * m_a, m_a, T_w_i, T_db, T_wb, f["c"], f["n"], cp_w)["T_w_o"] for L in LG_fine]
            ax.plot(LG_fine, T_model, color=col, label=f"{name}, model")
            ax.plot(LG, f["T_meas"], "o", color=col, mfc="white", mew=1.5, label=f"{name}, Sharif Fig. 14")
        ax.set_xlabel("L/G")
        ax.set_ylabel("outlet water temperature T$_{w,o}$ [°C]")
        ax.legend(frameon=False, fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        fig.savefig("validation.png", dpi=300)