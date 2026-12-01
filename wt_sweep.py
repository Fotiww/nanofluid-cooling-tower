"""
Nanoparticle loading sweep for the Sharif C2 tower (Braun model), with two caps:
  1. viscosity  - Sahin et al. (2023) correlation -> viscosity ratio, PER, pump penalty
  2. stability  - Sahin et al. (2023) zeta potential, |zeta| >= 30 mV at a given pH

c and n are only known at 0 and 0.15 wt% (Sharif Table 7), so two scenarios are used for c:
  linear      : c changes linearly with w through the two known points
  saturating  : c follows the measured trend of thermal conductivity enhancement
                with w (Sahin Fig. 4c), scaled to pass through 0.15 wt%
n is interpolated between the two known points and held at its 0.15 wt% value above it.
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from braun_sharif_c2 import braun, cp_nanofluid, T_w_i, T_wb, T_db, m_a

# operating point: Sharif mid flow, L/G = 1.25
m_w = 4 / 60
pH_cases = [6.0, 8.0]    #acidic and basic, Sahin et al. (2023)
zeta_min = 30.0          # mV, stability criterion used by Sahin et al.
P_pump0 = 78.0           # W, Sharif Table 1

# Sharif Table 7, packing C2, Braun convention
c_w, n_w = 0.8682, -0.4433
c_nf, n_nf = 2.1533, -0.2505
w_ref = 0.15             # wt%

w_list = np.array([0, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5])   # wt% we want to sweep over, including the 0.15 wt% reference point
w_fine = np.linspace(0, 0.5, 51)                        #resolution for plotting


# Sahin et al. (2023) data

def mu_sahin(T, w):
    """Viscosity [mPa s], T in C, w in wt%. Eq. 7 with the T and phi labels corrected."""
    A, B, C, D, E, F = 1.48458, -0.02891, 0.31797, 1.98e-4, -0.01718, -0.00405          # table 2 sahin et al. (2023)
    return A + B * T + C * w + D * T**2 + E * w**2 + F * T * w

# thermal conductivity enhancement [%], read from Fig. 4c, average of 30 and 35 C
k_w = np.array([0, 0.1, 0.25, 0.5, 0.75, 1.0])
k_enh = np.array([0, 5.75, 12.75, 17.0, 18.75, 20.75])

# zeta potential [mV], read from Fig. 10
zeta_pH = np.array([2.2, 3.8, 5.9, 7.9, 9.5, 11.3])
zeta_w = np.array([0.1, 0.25, 0.5, 0.75, 1.0])
zeta_tab = np.array([
    [ 2, -16, -34, -54, -50, -53],   # 0.1 wt%
    [ 4, -18, -28, -38, -48, -50],   # 0.25
    [ 5, -13, -25, -42, -46, -52],   # 0.5
    [ 4,  -4, -20, -45, -46, -52],   # 0.75
    [ 4, -19, -29, -41, -43, -48],   # 1.0
])


def zeta_abs(w, pH):
    """|zeta| [mV], interpolated in pH then in w; held constant below 0.1 wt%."""
    at_pH = np.array([np.interp(pH, zeta_pH, row) for row in zeta_tab])
    return abs(np.interp(max(w, zeta_w[0]), zeta_w, at_pH))


# c saturating shape fitted to the conductivity enhancement
def sat(w, a, w0):
    return a * (1 - np.exp(-w / w0))

(a_fit, w0_fit), _ = curve_fit(sat, k_w, k_enh, p0=[20, 0.3])


def fraction(w, scenario):
    """Fraction of the 0 -> 0.15 wt% change in c and n reached at w."""
    if scenario == "linear":
        return w / w_ref
    return sat(w, a_fit, w0_fit) / sat(w_ref, a_fit, w0_fit)


def c_n(w, scenario):
    # n is interpolated up to 0.15 wt% and held there above it: extrapolating it
    # linearly would push n above 0, outside the physical range
    f = fraction(w, scenario)
    f_n = min(w / w_ref, 1.0)
    return c_w + f * (c_nf - c_w), n_w + f_n * (n_nf - n_w)


# sweep
"""
1. get c and n for this loading.
2.run braun() to get effectiveness, T_w,o and Q.
3. viscosity ratio at the average water temperature (Sahin's correlation, relative to plain water).
4. conductivity ratio, from the fitted curve.
5. PER = viscosity increase ÷ conductivity increase.
6. extra pump power, two bounds: turbulent (μ^0.25) and laminar (μ)."""

def run(w, scenario):
    c, n = c_n(w, scenario)
    r = braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_nanofluid(w / 100))
    T_mean = 0.5 * (T_w_i + r["T_w_o"])
    mu_ratio = mu_sahin(T_mean, w) / mu_sahin(T_mean, 0)
    k_ratio = 1 + sat(w, a_fit, w0_fit) / 100
    per = (mu_ratio - 1) / (k_ratio - 1) if w > 0 else np.nan
    # pump penalty bounds: friction ~ mu^0.25 (turbulent) to mu^1 (laminar)
    dP_turb = P_pump0 * (mu_ratio**0.25 - 1)
    dP_lam = P_pump0 * (mu_ratio - 1)
    return dict(c=c, n=n, eps=r["efficiency"], T_w_o=r["T_w_o"], Q=r["Q"],
                mu_ratio=mu_ratio, per=per, dP_turb=dP_turb, dP_lam=dP_lam)


def max_stable_loading(pH, w_hi=0.5):
    ws = np.linspace(0, w_hi, 501)
    ok = [w for w in ws if zeta_abs(w, pH) >= zeta_min]
    return max(ok)


if __name__ == "__main__":
    scenarios = ["linear", "saturating"]
    res = {s: [run(w, s) for w in w_list] for s in scenarios}
    fine = {s: [run(w, s) for w in w_fine] for s in scenarios}
    Q0 = res["linear"][0]["Q"]

    print(f"saturating fit: enhancement = {a_fit:.2f} (1 - exp(-w/{w0_fit:.3f}))  [%]")
    for s in scenarios:
        print(f"\n{s}")
        print(" wt%    c      n       eps    T_w,o   dQ [W]  mu_r    PER   dP_pump [W]   |zeta| pH6/pH8")
        for w, r in zip(w_list, res[s]):
            z6, z8 = zeta_abs(w, 6), zeta_abs(w, 8)
            ok6 = "ok" if z6 >= zeta_min else "x "
            ok8 = "ok" if z8 >= zeta_min else "x "
            per = f"{r['per']:5.2f}" if w > 0 else "  -  "
            print(f" {w:4.2f}  {r['c']:5.3f} {r['n']:+6.3f}  {r['eps']:5.3f}  {r['T_w_o']:6.2f}  "
                  f"{(r['Q'] - Q0) * 1000:6.0f}  {r['mu_ratio']:5.3f}  {per}  "
                  f"{r['dP_turb']:4.1f}-{r['dP_lam']:4.1f}    {z6:4.0f} {ok6}/{z8:4.0f} {ok8}")


    # ---------- figures ----------

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    colors = {"linear": "#1f5fa8", "saturating": "#e07b00"}

    # unstable region at pH 6
    unstable6 = [w for w in w_fine if zeta_abs(w, 6) < zeta_min]
    w_unstable = min(unstable6) if unstable6 else None

    for s in scenarios:
        ax[0, 0].plot(w_fine, [r["eps"] for r in fine[s]], color=colors[s], label=s)
        ax[0, 0].plot(w_list, [r["eps"] for r in res[s]], "o", color=colors[s], ms=5)
        ax[0, 1].plot(w_fine, [r["T_w_o"] for r in fine[s]], color=colors[s], label=s)
        ax[0, 1].plot(w_list, [r["T_w_o"] for r in res[s]], "o", color=colors[s], ms=5)
    for a in (ax[0, 0], ax[0, 1]):
        a.axvline(w_ref, color="grey", ls=":", lw=1)
        a.text(w_ref, a.get_ylim()[0], " Sharif data", fontsize=8, color="grey", va="bottom")
        if w_unstable is not None:
            a.axvspan(w_unstable, 0.5, color="#d62728", alpha=0.08)
    ax[0, 0].set_ylabel("effectiveness")
    ax[0, 1].set_ylabel("T$_{w,o}$ [°C]")
    ax[0, 0].legend(frameon=False)
    ax[0, 0].set_title("(a) effectiveness  (red: unstable at pH 6)", fontsize=10)
    ax[0, 1].set_title("(b) outlet water temperature", fontsize=10)

    # cap 1: viscosity
    mu_r = [r["mu_ratio"] for r in fine["linear"]]
    ax[1, 0].plot(w_fine, mu_r, color="#444")
    ax[1, 0].set_ylabel("μ$_{nf}$ / μ$_{bf}$")
    ax2 = ax[1, 0].twinx()
    ax2.plot(w_fine[1:], [r["per"] for r in fine["linear"]][1:], color="#2ca02c", ls="--")
    ax2.axhline(5, color="#2ca02c", lw=0.8)
    ax2.set_ylabel("PER (limit 5)", color="#2ca02c")
    ax2.set_ylim(0, 6)
    ax[1, 0].set_title("(c) cap 1: viscosity ratio and PER", fontsize=10)

    # cap 2: stability
    for pH, ls in zip(pH_cases, ["-", "--"]):
        ax[1, 1].plot(w_fine, [zeta_abs(w, pH) for w in w_fine], color="#444", ls=ls, label=f"pH {pH:.0f}")
    ax[1, 1].axhline(zeta_min, color="#d62728", lw=1)
    ax[1, 1].text(0.5, zeta_min + 1, "30 mV", color="#d62728", ha="right", fontsize=8)
    ax[1, 1].set_ylabel("|ζ| [mV]")
    ax[1, 1].legend(frameon=False)
    ax[1, 1].set_title("(d) cap 2: stability", fontsize=10)

    for a in ax.flat:
        a.set_xlabel("Fe$_3$O$_4$ loading [wt%]")
        a.spines[["top", "right"]].set_visible(False)
    ax2.spines[["top"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("wt_sweep.png", dpi=300)