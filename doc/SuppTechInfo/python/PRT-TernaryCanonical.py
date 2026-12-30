"""
Diagram of the canonical triangle for the generalized Pollock's method used by
the MODFLOW 6 PRT Model. Each triangular subcell maps to this triangle in
barycentric coordinates. Shows an example particle path that exits through the
cell face.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
PATH = "#2166ac"
FS = 8


def draw_triangle(ax):
    ax.fill([0, 1, 0], [0, 0, 1], color=FILL, lw=0)
    ax.plot([1, 0, 0], [0, 1, 0], color="0.6", lw=0.8)
    ax.plot([0, 1], [0, 0], color="black", lw=1.2)
    arrow = dict(arrowstyle="->", color="black", lw=0.8)
    ax.annotate("", xy=(1.3, 0), xytext=(1, 0), arrowprops=arrow)
    ax.annotate("", xy=(0, 1.3), xytext=(0, 1), arrowprops=arrow)
    ax.text(1.32, 0, r"$\alpha$", ha="left", va="center", fontsize=FS)
    ax.text(0, 1.34, r"$\beta$", ha="center", va="bottom", fontsize=FS)
    ax.text(-0.04, -0.04, "0", ha="right", va="top", fontsize=FS)
    ax.text(1, -0.05, "1", ha="center", va="top", fontsize=FS)
    ax.text(-0.05, 1, "2", ha="right", va="center", fontsize=FS)
    ax.text(0.5, -0.05, r"cell face, $\beta = 0$", ha="center", va="top", fontsize=FS)
    ax.text(0.55, 0.53, r"$\gamma = 0$", ha="left", va="bottom", fontsize=FS)
    ax.text(-0.05, 0.5, r"$\alpha = 0$", ha="right", va="center", fontsize=FS)

    # example path
    s = np.linspace(0, 1, 50)
    start, end = np.array([0.2, 0.45]), np.array([0.6, 0.0])
    ctrl = np.array([0.28, 0.12])
    path = (
        np.outer((1 - s) ** 2, start)
        + np.outer(2 * s * (1 - s), ctrl)
        + np.outer(s**2, end)
    )
    ax.plot(*path.T, color=PATH, lw=1.2)
    ax.annotate(
        "",
        xy=path[-1],
        xytext=path[-4],
        arrowprops=dict(arrowstyle="->", color=PATH, lw=1.2),
    )
    ax.plot(*start, "o", color="black", ms=3)
    ax.text(
        0.2, 0.48, r"$(\alpha_i, \beta_i)$", ha="center", va="bottom", fontsize=FS - 1
    )
    ax.set_xlim(-0.35, 1.5)
    ax.set_ylim(-0.25, 1.5)


with styles.USGSPlot():
    plt.rcParams["mathtext.fontset"] = "cm"
    fig, ax = plt.subplots(figsize=(3.0, 2.9), constrained_layout=True)
    draw_triangle(ax)
    ax.set_aspect("equal")
    ax.axis("off")

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernaryCanonical.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernaryCanonical.pdf")
