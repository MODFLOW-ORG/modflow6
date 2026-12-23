"""
Diagram of a cell divided into triangular subcells for the generalized
Pollock's method used by the MODFLOW 6 PRT Model. The subcells meet at the
cell centroid. Cell vertices are in clockwise order, so subcell vertex 1 is
the next vertex clockwise from subcell vertex 0.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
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


with styles.USGSPlot():
    fig, ax = plt.subplots(figsize=(3.0, 2.9), constrained_layout=True)
    draw_cell(ax)
    ax.set_aspect("equal")
    ax.axis("off")

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernarySubcell.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernarySubcell.pdf")
