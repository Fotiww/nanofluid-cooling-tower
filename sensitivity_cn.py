"""
Two-parameter sensitivity of tower effectiveness to c and n, limited by the
loading caps from wt_sweep.py.

  - surface eps(c, n) at three L/G ratios
  - green outline : literature range for c and n
  - loading paths : (c, n) reached by Fe3O4 loading from 0 to 0.5 wt%,
                    solid where stable at pH 6, dashed where only stable at pH 8
  - sensitivity indices computed over the cap-limited box
"""
import numpy as np
import matplotlib.pyplot as plt
from braun_sharif_c2 import braun, cp_nanofluid, T_w_i, T_wb, T_db, m_a
from wt_sweep import c_n, zeta_abs, zeta_min, max_stable_loading, c_w, n_w, n_nf

# literature range, extended to cover Sharif Table 7
c_lit = (0.3, 4.0)
n_lit = (-1.1, -0.1)

# plotted range: c extended so the plateau is visible
c_range = (0.3, 6.0)
n_range = n_lit
c_pts, n_pts = 57, 41

LG_list = [0.625, 1.25, 1.875]       # m_w = 2, 4, 6 kg/min
cp_w = cp_nanofluid(0.0015)
scenarios = {"lower": "#e07b00", "upper": "#7b3fa0"}   # assumed bounds above 0.15 wt% (wt_sweep.py)
w_marks = [0, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5]

# cap-limited box: c from water to the largest c reached while stable, n between Sharif's two values
w_max = {pH: max_stable_loading(pH) for pH in (6, 8)}
cap_box = {pH: ((c_w, max(c_n(w_max[pH], s)[0] for s in scenarios)), (n_w, n_nf)) for pH in (6, 8)}


def eps(c, n, LG):
    return braun(LG * m_a, m_a, T_w_i, T_db, T_wb, c, n, cp_w)["efficiency"]


def indices(c_box, n_box, LG, npts=31):
    """First-order variance-based indices over a box, c and n independent and uniform."""
    cs_ = np.linspace(*c_box, npts)
    ns_ = np.linspace(*n_box, npts)
    E = np.array([[eps(c, n, LG) for c in cs_] for n in ns_])
    var = E.var()
    S_c = E.mean(axis=0).var() / var
    S_n = E.mean(axis=1).var() / var
    return S_c, S_n


cs = np.linspace(*c_range, c_pts)
ns = np.linspace(*n_range, n_pts)
C, N = np.meshgrid(cs, ns)

print("max stable loading:  pH 6 = %.3f wt%%,  pH 8 = %.3f wt%%" % (w_max[6], w_max[8]))
for pH, (cb, nb) in cap_box.items():
    print(f"cap box at pH {pH}:  c {cb[0]:.3f} to {cb[1]:.3f},  n {nb[0]:.3f} to {nb[1]:.3f}")

print("\nL/G     literature box     cap box pH 6       cap box pH 8")
print("        S_c    S_n         S_c    S_n         S_c    S_n")
results = {}
for LG in LG_list:
    lit = indices(c_lit, n_lit, LG)
    p6 = indices(*cap_box[6], LG)
    p8 = indices(*cap_box[8], LG)
    results[LG] = dict(lit=lit, p6=p6, p8=p8)
    print(f"{LG:5.3f}   {lit[0]:.3f}  {lit[1]:.3f}       {p6[0]:.3f}  {p6[1]:.3f}       {p8[0]:.3f}  {p8[1]:.3f}")


for LG in LG_list:
    E = np.array([[eps(c, n, LG) for c in cs] for n in ns])

    fig = plt.figure(figsize=(10, 7))
    ax = fig.add_subplot(projection="3d")
    ax.computed_zorder = False
    surf = ax.plot_surface(C, N, E, cmap="Blues", vmin=0, vmax=1, edgecolor="#555",
                           linewidth=0.12, alpha=0.75, zorder=1)

    # literature box
    ci = cs[cs <= c_lit[1]]
    for pc, pn in [(ci, np.full_like(ci, n_lit[0])), (ci, np.full_like(ci, n_lit[1])),
                   (np.full(len(ns), c_lit[1]), ns)]:
        ax.plot(pc, pn, [eps(c, n, LG) for c, n in zip(pc, pn)], color="#2ca02c", lw=1.8, zorder=6)

    # loading paths
    for s, col in scenarios.items():
        ws = np.linspace(0, 0.5, 51)
        cn = [c_n(w, s) for w in ws]
        e = [eps(c, n, LG) + 0.004 for c, n in cn]
        stable = np.array([w <= w_max[6] for w in ws])
        idx = np.argmax(~stable)
        ax.plot([p[0] for p in cn[:idx + 1]], [p[1] for p in cn[:idx + 1]], e[:idx + 1],
                color=col, lw=2.6, zorder=9, label=f"{s} bound (stable at pH 6)")
        ax.plot([p[0] for p in cn[idx:]], [p[1] for p in cn[idx:]], e[idx:],
                color=col, lw=2.0, ls="--", zorder=9, label=f"{s} bound (pH 8 only)")
        for w in w_marks:
            c, n = c_n(w, s)
            ax.scatter(c, n, eps(c, n, LG) + 0.004, s=22, color=col, edgecolors="white",
                       linewidths=0.8, depthshade=False, zorder=10)

    # label the loadings once, on the upper-bound path
    for w in [0, 0.15, w_max[6], 0.5]:
        c, n = c_n(w, "upper")
        ax.text(c - 0.2, n - 0.12, eps(c, n, LG) + 0.06, f"{w:.2f} wt%", fontsize=7.5, zorder=11,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.8))

    S6 = results[LG]["p6"]
    ax.set_xlabel("c")
    ax.set_ylabel("n (Braun)")
    ax.set_zlabel("effectiveness")
    ax.set_zlim(0, 1)
    ax.view_init(elev=30, azim=-135)
    ax.set_title(f"Effectiveness vs c and n, L/G = {LG}\n"
                 f"green: literature range;  paths: Fe$_3$O$_4$ loading 0-0.5 wt%;  "
                 f"cap box (pH 6): $S_c$ = {S6[0]:.2f}, $S_n$ = {S6[1]:.2f}", fontsize=9)
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    fig.colorbar(surf, ax=ax, shrink=0.5, pad=0.08)
    fig.savefig(f"eps_surface_LG{LG:.3f}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # same information as a flat map, where the paths are easier to read
    fig, ax = plt.subplots(figsize=(8, 5))
    cf = ax.contourf(C, N, E, levels=np.arange(0, 1.01, 0.05), cmap="Blues", vmin=0, vmax=1)
    cl = ax.contour(C, N, E, levels=np.arange(0.1, 1.0, 0.1), colors="#444", linewidths=0.5)
    ax.clabel(cl, fmt="%.1f", fontsize=7)
    ax.add_patch(plt.Rectangle((c_lit[0], n_lit[0]), c_lit[1] - c_lit[0], n_lit[1] - n_lit[0],
                               fill=False, ec="#2ca02c", lw=1.8, label="literature range"))
    for s, col in scenarios.items():
        ws = np.linspace(0, 0.5, 51)
        cn = np.array([c_n(w, s) for w in ws])
        k = np.searchsorted(ws, w_max[6], side="right")
        ax.plot(cn[:k, 0], cn[:k, 1], color=col, lw=2.6, label=f"{s} bound, stable at pH 6")
        ax.plot(cn[k - 1:, 0], cn[k - 1:, 1], color=col, lw=2, ls="--", label=f"{s} bound, pH 8 only")
        for w in w_marks:
            c, n = c_n(w, s)
            ax.plot(c, n, "o", ms=5, color=col, mec="white", mew=0.8)
    for w in [0, 0.15, 0.3, 0.5]:
        c, n = c_n(w, "upper")
        ax.annotate(f"{w:g} wt%", (c, n), xytext=(4, 6), textcoords="offset points", fontsize=8)
    ax.set_xlabel("c")
    ax.set_ylabel("n (Braun)")
    ax.set_title(f"Effectiveness, L/G = {LG}", fontsize=10)
    ax.legend(fontsize=8, frameon=True, loc="lower right")
    fig.colorbar(cf, ax=ax, label="effectiveness")
    fig.tight_layout()
    fig.savefig(f"eps_map_LG{LG:.3f}.png", dpi=300)
    plt.close(fig)


# index comparison
fig, ax = plt.subplots(figsize=(7, 4))
x = np.arange(len(LG_list))
for k, (key, lab, col) in enumerate([("lit", "literature box", "#9ecae1"),
                                     ("p6", "cap box, pH 6", "#1f5fa8"),
                                     ("p8", "cap box, pH 8", "#08306b")]):
    ax.bar(x + (k - 1) * 0.27, [results[L][key][1] for L in LG_list], 0.25, label=lab, color=col)
ax.set_xticks(x, [f"L/G = {L}" for L in LG_list])
ax.set_ylabel("$S_n$")
ax.legend(frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig("sensitivity_indices.png", dpi=300)
plt.close(fig)