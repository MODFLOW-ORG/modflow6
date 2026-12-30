"""
Vertex velocity diagram for the generalized Pollock's method used by the
MODFLOW 6 PRT Model.

A cell divided into triangular subcells. Each cell vertex has two velocities,
one for each subcell that shares it, drawn from the vertex. Also shown are the
normal velocities at the midpoints of the cell faces and the internal faces,
and the velocity at the centroid. A dashed line through the tip of each cell
face normal velocity, parallel to the face, passes through the tips of the
vertex velocities of that face's subcell, since the normal velocity is uniform
along the face.

The velocities solve the constraints described in the chapter for an example
set of face flows: known face-normal velocities, continuity across internal
faces, equal divergence in all subcells, the centroid condition, and zero
circulation around the loop through the midpoints of the internal faces.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

EXT = "#1b9e77"
INT = "#6baed6"
V0 = "#e7298a"
V1 = "#7570b3"
CTR = "black"

# a rectangle with a triangle on one side, clockwise
VERTS = np.array([(0.0, 1.0), (1.5, 1.0), (1.5, -1.0), (0.0, -1.0), (-1.0, 0.0)])
# inflow through each face, from vertex i to vertex i + 1
INFLOW = np.array([-1.2, -1.6, -0.6, -0.85, -0.35])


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
        rhs.append(-inflow.sum() / area)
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


def arrow(ax, p, v, color, scale, lw=1.2):
    ax.annotate(
        "",
        xy=p + scale * v,
        xytext=p,
        arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0),
    )


def draw_cell(ax, v0, v1, vc, ctr, scale):
    n = len(VERTS)
    nxt = np.roll(VERTS, -1, axis=0)
    for v in VERTS:
        ax.plot(*np.array([v, ctr]).T, color="0.6", lw=0.8)
    ax.plot(*np.vstack([VERTS, VERTS[:1]]).T, color="black", lw=1.4)
    for i in range(n):
        a, b = VERTS[i], nxt[i]
        e = b - a
        length = np.hypot(*e)
        vn = INFLOW[i] / length * np.array([e[1], -e[0]]) / length
        arrow(ax, (a + b) / 2, vn, EXT, scale)
        tips = np.array([a + scale * v0[i], b + scale * v1[i]])
        ax.plot(*tips.T, color=EXT, lw=0.8, ls="--")
        # normal velocity at the midpoint of the internal face at vertex i
        s = a - ctr
        sn = np.array([-s[1], s[0]]) / np.hypot(*s)
        arrow(ax, (a + ctr) / 2, (sn @ (v0[i] + vc) / 2) * sn, INT, scale)
    for k in range(n):
        # longer of the two first, so both stay visible
        pair = [(v0[k], V0), (v1[k - 1], V1)]
        pair.sort(key=lambda p: -np.hypot(*p[0]))
        for v, color in pair:
            arrow(ax, VERTS[k], v, color, scale)
    arrow(ax, ctr, vc, CTR, scale)
    ax.plot(*VERTS.T, "o", color="black", ms=3)
    ax.plot(*ctr, "o", color="0.45", ms=3)


v0, v1, vc = vertex_velocities(VERTS, INFLOW)
ctr = polygon_centroid(VERTS)
scale = 1.0 / np.hypot(*np.vstack([v0, v1]).T).max()

with styles.USGSPlot():
    fig, ax = plt.subplots(figsize=(3.6, 3.4), constrained_layout=True)
    draw_cell(ax, v0, v1, vc, ctr, scale)
    ax.set_aspect("equal")
    ax.axis("off")

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernaryVertexVelocity.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernaryVertexVelocity.pdf")
