"""
Triangular subcell diagram for the generalized Pollock's method used by the
MODFLOW 6 PRT Model.

Panel A: a cell divided into triangular subcells that meet at its centroid
Panel B: the canonical triangle in barycentric coordinates that each subcell maps to

Cell vertices are in clockwise order, so subcell vertex 1 is the next
vertex clockwise from subcell vertex 0.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
PATH = "#2166ac"
FS = 8


def polygon_centroid(xy):
    x, y = xy.T
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    cross = x * yn - xn * y
    return np.array([((x + xn) * cross).sum(), ((y + yn) * cross).sum()]) / (
        3.0 * cross.sum()
    )


def draw_cell(ax):
    # clockwise, starting with subcell vertices 0 and 1
    verts = np.array([(2.6, 0.0), (0.0, 0.3), (0.1, 2.4), (1.9, 3.3), (3.6, 1.8)])
    ctr = polygon_centroid(verts)
    ax.fill(*np.array([verts[0], verts[1], ctr]).T, color=FILL, lw=0)
    for v in verts:
        ax.plot(*np.array([v, ctr]).T, color="0.6", lw=0.8)
    ax.plot(*np.vstack([verts, verts[:1]]).T, color="black", lw=1.2)
    ax.plot(*ctr, "o", color="black", ms=3)
    ax.text(2.7, -0.08, "0", ha="left", va="top", fontsize=FS)
    ax.text(-0.1, 0.22, "1", ha="right", va="top", fontsize=FS)
    ax.text(ctr[0], ctr[1] + 0.14, "2", ha="center", va="bottom", fontsize=FS)
    ax.set_xlim(-0.5, 4.1)
    ax.set_ylim(-0.6, 3.7)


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
    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.9), constrained_layout=True)
    titles = ("Cell and subcells", "Canonical triangle")
    for ax, draw, letter, title in zip(axes, (draw_cell, draw_triangle), "AB", titles):
        draw(ax)
        ax.set_aspect("equal")
        ax.axis("off")
        styles.heading(ax=ax, letter=letter, heading=title)

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernarySubcell.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernarySubcell.pdf")
