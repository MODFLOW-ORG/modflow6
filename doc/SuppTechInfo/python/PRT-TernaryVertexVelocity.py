"""
Vertex velocity diagram for the generalized Pollock's method used by the
MODFLOW 6 PRT Model.

A cell divided into triangular subcells, with two velocities at each cell
vertex, one for each subcell that shares it, and one at the centroid. The two
subcells that share one vertex, and their velocities there, are colored to match.

The velocities solve the constraints described in the chapter for an example
set of face flows: known face-normal velocities, continuity across internal
faces, equal divergence in all subcells, the centroid condition, and zero
circulation around the loop through the midpoints of the internal faces.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
FILL2 = "#f4dcd6"
VEL = "#2166ac"
VEL2 = "#b2182b"
OTHER = "0.45"
CTR = "black"
FS = 8

# clockwise, as in the subcell figure
VERTS = np.array([(2.6, 0.0), (0.0, 0.3), (0.1, 2.4), (1.9, 3.3), (3.6, 1.8)])
# inflow through each face, from vertex i to vertex i + 1; sums to zero
INFLOW = np.array([3.0, 0.5, -0.5, -2.75, -0.25])
# vertex whose two velocities are highlighted
KV = 2


def polygon_centroid(xy):
    x, y = xy.T
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    cross = x * yn - xn * y
    return np.array([((x + xn) * cross).sum(), ((y + yn) * cross).sum()]) / (
        3.0 * cross.sum()
    )


def vertex_velocities(verts, inflow):
    """Solve for the two velocities at each vertex and the centroid velocity.

    Returns (v0, v1, vc), where v0[i] and v1[i] are the velocities of subcell
    i at vertices i and i + 1.
    """
    n = len(verts)
    nxt = np.roll(verts, -1, axis=0)
    ctr = polygon_centroid(verts)
    area = abs(np.sum(verts[:, 0] * nxt[:, 1] - nxt[:, 0] * verts[:, 1])) / 2
    nunk = 4 * n + 2
    ic = 4 * n

    def i0(i):
        return 4 * i

    def i1(i):
        return 4 * i + 2

    rows, rhs, grads, areas = [], [], [], []
    for i in range(n):
        e = nxt[i] - verts[i]
        length = np.hypot(*e)
        inward = np.array([e[1], -e[0]]) / length
        for k in (i0(i), i1(i)):
            r = np.zeros(nunk)
            r[k : k + 2] = inward
            rows.append(r)
            rhs.append(inflow[i] / length)
        # continuity across the internal face at vertex i
        s = verts[i] - ctr
        sn = np.array([-s[1], s[0]])
        r = np.zeros(nunk)
        r[i0(i) : i0(i) + 2] = sn
        j = i1((i - 1) % n)
        r[j : j + 2] -= sn
        rows.append(r)
        rhs.append(0.0)
        m = np.array([[*verts[i], 1], [*nxt[i], 1], [*ctr, 1]])
        grads.append(np.linalg.inv(m)[:2])
        areas.append(abs(np.linalg.det(m)) / 2)
    # equal divergence in all but one subcell
    for i in range(n - 1):
        r = np.zeros(nunk)
        for w, k in enumerate((i0(i), i1(i), ic)):
            r[k] += grads[i][0, w]
            r[k + 1] += grads[i][1, w]
        rows.append(r)
        rhs.append(inflow.sum() / area)
    # centroid velocity is the area-weighted mean of the vertex velocities
    for d in (0, 1):
        r = np.zeros(nunk)
        r[ic + d] = 1.0
        for i in range(n):
            w = areas[i] / area / 2
            r[i0(i) + d] -= w
            r[i1(i) + d] -= w
        rows.append(r)
        rhs.append(0.0)
    # zero circulation around the loop through internal-face midpoints
    mid = (verts + ctr) / 2
    r = np.zeros(nunk)
    for i in range(n):
        seg = mid[(i + 1) % n] - mid[i]
        for d in (0, 1):
            r[i0(i) + d] += seg[d] / 4
            r[i1(i) + d] += seg[d] / 4
            r[ic + d] += seg[d] / 2
    rows.append(r)
    rhs.append(0.0)
    x = np.linalg.solve(np.array(rows), np.array(rhs))
    v0 = np.array([x[i0(i) : i0(i) + 2] for i in range(n)])
    v1 = np.array([x[i1(i) : i1(i) + 2] for i in range(n)])
    return v0, v1, x[ic : ic + 2]


def arrow(ax, p, v, color, scale):
    ax.annotate(
        "",
        xy=p + scale * v,
        xytext=p,
        arrowprops=dict(arrowstyle="->", color=color, lw=1.0, shrinkA=0, shrinkB=0),
    )


def draw_cell(ax, v0, v1, vc, ctr, scale):
    n = len(VERTS)
    # subcells KV - 1 and KV share vertex KV
    ax.fill(*np.array([VERTS[KV - 1], VERTS[KV], ctr]).T, color=FILL, lw=0)
    ax.fill(*np.array([VERTS[KV], VERTS[(KV + 1) % n], ctr]).T, color=FILL2, lw=0)
    for v in VERTS:
        ax.plot(*np.array([v, ctr]).T, color="0.6", lw=0.8)
    ax.plot(*np.vstack([VERTS, VERTS[:1]]).T, color="black", lw=1.2)
    for i in range(n):
        # each vertex velocity drawn from a point just inside its subcell
        a, b = VERTS[i], VERTS[(i + 1) % n]
        c0 = VEL2 if i == KV else OTHER
        c1 = VEL if i == KV - 1 else OTHER
        arrow(ax, a + 0.12 * (b - a) + 0.06 * (ctr - a), v0[i], c0, scale)
        arrow(ax, b + 0.12 * (a - b) + 0.06 * (ctr - b), v1[i], c1, scale)
    arrow(ax, ctr, vc, CTR, scale)
    ax.plot(*ctr, "o", color="black", ms=3)
    ax.set_xlim(-0.6, 4.2)
    ax.set_ylim(-0.6, 3.8)


v0, v1, vc = vertex_velocities(VERTS, INFLOW)
ctr = polygon_centroid(VERTS)
scale = 0.7 / max(np.abs(np.vstack([v0, v1, vc[None]])).max(), 1e-30)

with styles.USGSPlot():
    plt.rcParams["mathtext.fontset"] = "cm"
    fig, ax = plt.subplots(figsize=(3.2, 2.9), constrained_layout=True)
    draw_cell(ax, v0, v1, vc, ctr, scale)
    ax.set_aspect("equal")
    ax.axis("off")

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernaryVertexVelocity.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernaryVertexVelocity.pdf")
