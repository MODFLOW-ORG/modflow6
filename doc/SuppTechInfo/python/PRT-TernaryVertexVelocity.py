"""
Vertex velocity diagram for the generalized Pollock's method used by the
MODFLOW 6 PRT Model.

Panel A: a cell divided into triangular subcells, with two velocities at each
cell vertex, one for each subcell that shares it, and one at the centroid
Panel B: the two velocities at one cell vertex, which have the same component
normal to the internal face between the two subcells

The velocities solve the constraints described in the chapter for an example
set of face flows: known face-normal velocities, continuity across internal
faces, equal divergence in all subcells, the centroid condition, and zero
circulation around the loop through the midpoints of the internal faces.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
VEL = "#2166ac"
VEL2 = "#b2182b"
CTR = "black"
FS = 8

# clockwise, as in the subcell figure
VERTS = np.array([(2.6, 0.0), (0.0, 0.3), (0.1, 2.4), (1.9, 3.3), (3.6, 1.8)])
# inflow through each face, from vertex i to vertex i + 1; sums to zero
INFLOW = np.array([0.0, 0.0, 1.0, 0.0, -1.0])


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
    ax.fill(*np.array([VERTS[0], VERTS[1], ctr]).T, color=FILL, lw=0)
    for v in VERTS:
        ax.plot(*np.array([v, ctr]).T, color="0.6", lw=0.8)
    ax.plot(*np.vstack([VERTS, VERTS[:1]]).T, color="black", lw=1.2)
    for i in range(n):
        # each vertex velocity drawn from a point just inside its subcell
        a, b = VERTS[i], VERTS[(i + 1) % n]
        c0 = VEL2 if i == 1 else VEL
        arrow(ax, a + 0.12 * (b - a) + 0.06 * (ctr - a), v0[i], c0, scale)
        arrow(ax, b + 0.12 * (a - b) + 0.06 * (ctr - b), v1[i], VEL, scale)
    arrow(ax, ctr, vc, CTR, scale)
    ax.plot(*ctr, "o", color="black", ms=3)
    ax.text(VERTS[1][0] - 0.1, VERTS[1][1], "1", ha="right", va="top", fontsize=FS)
    ax.set_xlim(-0.6, 4.2)
    ax.set_ylim(-0.6, 3.8)


def draw_vertex(ax, v0, v1, ctr):
    # cell vertex 1 is shared by subcell 0 (shaded) and subcell 1
    p = VERTS[1]

    def unit(d):
        return d / np.hypot(*d)

    s = unit(ctr - p)
    sn = np.array([-s[1], s[0]])
    va, vb = v1[0], v0[1]
    scale = 1.0 / max(np.hypot(*va), np.hypot(*vb))
    ext = 1.5
    e0, e2 = unit(VERTS[0] - p), unit(VERTS[2] - p)
    ax.fill(*np.array([p, p + ext * e0, p + ext * s]).T, color=FILL, lw=0)
    ax.plot(*np.array([p, p + ext * s]).T, color="0.6", lw=0.8)
    for d in (e0, e2):
        ax.plot(*np.array([p, p + ext * d]).T, color="black", lw=1.2)
    vn = np.dot(va, sn) * sn
    arrow(ax, p, vn, "black", scale)
    arrow(ax, p, va, VEL, scale)
    arrow(ax, p, vb, VEL2, scale)
    for v, c in ((va, VEL), (vb, VEL2)):
        ax.plot(*np.array([p + scale * v, p + scale * vn]).T, ":", color=c, lw=0.8)
    ax.plot(*p, "o", color="black", ms=3)
    ax.text(*(p + ext * s + 0.05 * s), "internal face", ha="left", va="bottom", fontsize=FS)
    ax.text(*(p - 0.08 * s), "1", ha="right", va="top", fontsize=FS)
    pts = np.array([p, p + ext * e0, p + ext * e2, p + ext * s,
                    p + scale * va, p + scale * vb, p + scale * vn])
    lo, hi = pts.min(0) - 0.25, pts.max(0) + 0.35
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])


v0, v1, vc = vertex_velocities(VERTS, INFLOW)
ctr = polygon_centroid(VERTS)
scale = 0.5 / max(np.abs(np.vstack([v0, v1, vc[None]])).max(), 1e-30)

with styles.USGSPlot():
    plt.rcParams["mathtext.fontset"] = "cm"
    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.9), constrained_layout=True)
    draw_cell(axes[0], v0, v1, vc, ctr, scale)
    draw_vertex(axes[1], v0, v1, ctr)
    titles = ("Cell and subcells", "One cell vertex")
    for ax, letter, title in zip(axes, "AB", titles):
        ax.set_aspect("equal")
        ax.axis("off")
        styles.heading(ax=ax, letter=letter, heading=title)

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernaryVertexVelocity.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernaryVertexVelocity.pdf")
