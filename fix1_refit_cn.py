"""
Side check (main comment #2): refit c and n with our own Braun model.
The main case everywhere else uses Sharif's published c and n (CN_MAIN).

Sharif's c and n were fitted with their Merkel method, so validating against the
same points is circular. Here c and n are fitted by least squares on the measured
quantity (T_w,o), then checked by leave-one-out (fit on 4 points, predict the 5th).

Fitting ln NTU vs ln(L/G) was tried first but is ill-conditioned for the nanofluid:
at high L/G the measured T_w,o is within ~0.3 K of the lowest value the air can
reach (outlet air saturated), so the NTU backed out of that point blows up.
The NTU = 30 column below shows that limit.

Two fits:
  free     : n unbounded
  bounded  : n kept in the physical range -1 <= n <= 0 (Braun convention)
"""
import numpy as np
from scipy.optimize import least_squares
from braun_sharif_c2 import braun, cp_nanofluid, fluids, m_w_list, m_a, T_w_i, T_db, T_wb

LG = m_w_list / m_a
n_bounds = {"free": (-1.5, 1.5), "bounded": (-1.0, 0.0)}

# Main case carried into the other fix files: Sharif's published c and n (Braun convention).
# The refit below is reported only as a side check (main comment #2): least-squares parameter
# estimation is outside the scope of the course project, and the free fit for the nanofluid
# gives n = +0.48, outside Braun's physical range (-1 <= n <= 0).
CN_MAIN = {name: (f["c"], f["n"]) for name, f in fluids.items()}

# refit values (free fit, and n bounded to -1..0); rerun this file and update these if
# T_meas, T_wb or the model change
CN_REFIT = {"water": (0.831, -0.291), "Fe3O4 0.15%": (2.330, 0.481)}
CN_REFIT_BOUNDED = {"water": (0.831, -0.291), "Fe3O4 0.15%": (2.282, 0.000)}


def T_model(m_w, c, n, cp_w):
    return braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w)["T_w_o"]


def fit_cn(m_w, T_meas, cp_w, n_lim, guess=(1.0, -0.4)):
    res = lambda p: [T_model(m, p[0], p[1], cp_w) - T for m, T in zip(m_w, T_meas)]
    r = least_squares(res, guess, bounds=((0.05, n_lim[0]), (20, n_lim[1])))
    return r.x


def rmse(e):
    return np.sqrt(np.mean(np.square(e)))


def refit_all():
    """refitted (c, n) for every fluid and both fits."""
    out = {}
    for name, f in fluids.items():
        cp_w = cp_nanofluid(f["w_np"])
        out[name] = {k: tuple(fit_cn(m_w_list, f["T_meas"], cp_w, lim)) for k, lim in n_bounds.items()}
    return out


if __name__ == "__main__":
    refit = refit_all()
    for name, f in fluids.items():
        cp_w = cp_nanofluid(f["w_np"])
        T_meas = np.array(f["T_meas"])
        T_lim = [T_model(m, 30, -1.0, cp_w) for m in m_w_list]
        e_sh = [T_model(m, f["c"], f["n"], cp_w) - T for m, T in zip(m_w_list, T_meas)]

        print(f"\n{name}   Sharif c, n = {f['c']:.3f}, {f['n']:+.3f}")
        print("  L/G    T_meas  T at NTU=30  err Sharif [K]")
        for i in range(len(LG)):
            print(f"  {LG[i]:5.3f}  {T_meas[i]:5.1f}   {T_lim[i]:5.2f}        {e_sh[i]:+5.2f}")
        print(f"  RMSE Sharif c,n = {rmse(e_sh):.2f} K")

        for k, lim in n_bounds.items():
            c, n = refit[name][k]
            e_fit = [T_model(m, c, n, cp_w) - T for m, T in zip(m_w_list, T_meas)]
            e_loo = []
            for i in range(len(LG)):
                keep = np.arange(len(LG)) != i
                c_i, n_i = fit_cn(m_w_list[keep], T_meas[keep], cp_w, lim, guess=(c, n))
                e_loo.append(T_model(m_w_list[i], c_i, n_i, cp_w) - T_meas[i])
            print(f"  {k:8s} c, n = {c:.3f}, {n:+.3f}   RMSE fit = {rmse(e_fit):.2f} K   "
                  f"leave-one-out = {rmse(e_loo):.2f} K   errors fit: {np.round(e_fit, 2)}")

    print("\nSection 1.2 numbers, L/G = 1.25 (Me = c (L/G)^n, Braun convention)")
    sh = {k: f["c"] * 1.25 ** f["n"] for k, f in fluids.items()}
    print(f"  Sharif c,n : Me water {sh['water']:.2f}, Fe3O4 {sh['Fe3O4 0.15%']:.2f}, "
          f"+{100 * (sh['Fe3O4 0.15%'] / sh['water'] - 1):.0f}%   c +"
          f"{100 * (fluids['Fe3O4 0.15%']['c'] / fluids['water']['c'] - 1):.0f}%")
    for k in n_bounds:
        (cw, nw), (cn, nn) = refit["water"][k], refit["Fe3O4 0.15%"][k]
        mw, mn = cw * 1.25 ** nw, cn * 1.25 ** nn
        print(f"  refit {k:7s}: Me water {mw:.2f}, Fe3O4 {mn:.2f}, +{100 * (mn / mw - 1):.0f}%   "
              f"c +{100 * (cn / cw - 1):.0f}%")

    print("\nmeasured cooling range T_w,i - T_w,o [K]")
    rw = T_w_i - np.array(fluids["water"]["T_meas"])
    rn = T_w_i - np.array(fluids["Fe3O4 0.15%"]["T_meas"])
    for i in range(len(LG)):
        print(f"  L/G {LG[i]:5.3f}:  water {rw[i]:4.1f}   Fe3O4 {rn[i]:4.1f}   +{100 * (rn[i] / rw[i] - 1):.0f}%")

    # figure: measured points, Sharif c,n, refit, and the saturated-air limit
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 12})
    LG_fine = np.linspace(LG.min(), LG.max(), 30)
    fig, ax = plt.subplots(figsize=(7.5, 6))
    for (name, f), col in zip(fluids.items(), ["#1f5fa8", "#d62728"]):
        cp_w = cp_nanofluid(f["w_np"])
        ax.plot(LG, f["T_meas"], "o", color=col, mfc="white", mew=1.8, ms=7, label=f"{name}, Sharif et al.")
        ax.plot(LG_fine, [T_model(L * m_a, *CN_REFIT[name], cp_w) for L in LG_fine], color=col,
                label=f"{name}, refit c, n")
        ax.plot(LG_fine, [T_model(L * m_a, f["c"], f["n"], cp_w) for L in LG_fine], color=col, ls="--",
                lw=1, label=f"{name}, Sharif c, n")
    cp_nf = cp_nanofluid(0.0015)
    ax.plot(LG_fine, [T_model(L * m_a, 20, -1.0, cp_nf) for L in LG_fine], color="grey", ls=":",
            label="saturated outlet air (NTU → ∞)")
    ax.set_xlabel("L/G")
    ax.set_ylabel("outlet water temperature T$_{w,o}$ [°C]")
    ax.legend(frameon=False, fontsize=9, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.15))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig("validation_refit.png", dpi=300)