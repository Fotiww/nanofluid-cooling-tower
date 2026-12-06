"""
Effectiveness surfaces over c and n at three L/G values, as one figure.
"""
import numpy as np
import matplotlib.pyplot as plt
from braun_sharif_c2 import braun, cp_nanofluid, T_w_i, T_db, T_wb, m_a

plt.rcParams.update({"font.size": 16, "axes.titlesize": 20, "axes.labelsize": 18,
                     "xtick.labelsize": 14, "ytick.labelsize": 14})

cs = np.linspace(0.3, 6.0, 39)
ns = np.linspace(-1.1, -0.1, 21)
C, N = np.meshgrid(cs, ns)
cp_w = cp_nanofluid(0.0015)
LGs = [0.625, 1.25, 1.875]

fig = plt.figure(figsize=(24, 7.5))
for k, LG in enumerate(LGs):
    m_w = LG * m_a
    E = np.array([[braun(m_w, m_a, T_w_i, T_db, T_wb, c, n, cp_w)["efficiency"]
                   for c in cs] for n in ns])

    ax = fig.add_subplot(1, 3, k + 1, projection="3d")
    surf = ax.plot_surface(C, N, E, cmap="Blues", vmin=0, vmax=1,
                           edgecolor="#555", linewidth=0.2, alpha=0.9)
    ax.set_xlabel("c", labelpad=12)
    ax.set_ylabel("n (Braun)", labelpad=14)
    if k == 0:
        ax.set_zlabel("effectiveness", labelpad=12)
    ax.set_zlim(0, 1)
    ax.view_init(elev=30, azim=-135)
    ax.set_title(f"({'abc'[k]}) L/G = {LG}")

plt.subplots_adjust(wspace=0.05)
fig.colorbar(surf, ax=fig.axes, shrink=0.6, pad=0.04, label="effectiveness")
plt.savefig("eps_surfaces.png", dpi=300, bbox_inches="tight")
plt.show()