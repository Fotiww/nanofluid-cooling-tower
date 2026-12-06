"""
Combine the sensitivity figures into one 2 x 2 panel figure.
Reads the PNGs made by sensitivity_cn.py, so run that first. Nothing is recalculated.
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg


def crop_white(img, pad=10):
    """Trim the white margins around a saved plot so its contents fill the panel."""
    rgb = img[..., :3]
    mask = (rgb < 0.97).any(axis=2)
    rows, cols = np.where(mask)
    r0, r1 = max(rows.min() - pad, 0), min(rows.max() + pad, img.shape[0])
    c0, c1 = max(cols.min() - pad, 0), min(cols.max() + pad, img.shape[1])
    return img[r0:r1, c0:c1]


panels = [
    ("eps_surface_LG0.625.png", "(a) L/G = 0.625"),
    ("eps_surface_LG1.250.png", "(b) L/G = 1.25"),
    ("eps_surface_LG1.875.png", "(c) L/G = 1.875"),
    ("sensitivity_indices.png", "(d) S$_n$ by range and L/G"),
]

fig, axes = plt.subplots(2, 2, figsize=(20, 16))
for ax, (file, label) in zip(axes.flat, panels):
    ax.imshow(crop_white(mpimg.imread(file)))
    ax.set_title(label, fontsize=20, loc="left", fontweight="bold")
    ax.axis("off")

fig.subplots_adjust(left=0.01, right=0.99, top=0.96, bottom=0.01, wspace=0.03, hspace=0.08)
fig.savefig("sensitivity_combined.png", dpi=300)
print("saved sensitivity_combined.png")