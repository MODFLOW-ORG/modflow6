"""
Diagram of a particle that enters a triangular subcell through an internal face,
for the generalized Pollock's method used by the MODFLOW 6 PRT Model.

Normal velocity is shown along all three faces, for uniform flow, shear, and
stretching. It is uniform along the cell face in every case, and can vary along
the internal faces. With shear, the particle turns and leaves through the face it
entered.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
PATH = "#2166ac"
FLOW = "#e08214"
FS = 8
SCALE = 0.11  # arrow length per unit velocity

BETA0 = 0.8  # starting beta, on the face alpha = 0
VBETA = -1.0  # beta velocity, with uniform flow and shear
BTURN = 0.45  # beta at which the alpha velocity is zero, with shear
SHEAR = 4.9
VALPHA0 = SHEAR * (BETA0 - BTURN)  # starting alpha velocity

# velocity coefficients (a0, waa, wab, b0, wbb), where
# v_alpha = a0 + waa * alpha + wab * beta and v_beta = b0 + wbb * beta
PANELS = (
    ("A", "Uniform flow", (VALPHA0, 0.0, 0.0, VBETA, 0.0)),
    ("B", "Shear", (VALPHA0 - SHEAR * BETA0, 0.0, SHEAR, VBETA, 0.0)),
    ("C", "Stretching", (1.0, 1.5, 0.0, -0.4, -1.5)),
)


def velocity(coefs, alpha, beta):
    a0, waa, wab, b0, wbb = coefs
    return np.array([a0 + waa * alpha + wab * beta, b0 + wbb * beta])


def face_arrows(ax, coefs, p0, p1, normal):
    """Draw the normal velocity along a face, outside the subcell."""
    normal = np.asarray(normal) / np.linalg.norm(normal)
    for s in np.linspace(0.1, 0.9, 7):
        p = (1 - s) * np.asarray(p0) + s * np.asarray(p1)
        vn = velocity(coefs, *p) @ normal  # positive outward
        if np.isclose(vn, 0, atol=0.05):
            continue
        offset = SCALE * abs(vn) * normal
        tail, head = (p, p + offset) if vn > 0 else (p + offset, p)
        ax.annotate(
            "",
            xy=head,
            xytext=tail,
            arrowprops=dict(
                arrowstyle="->,head_length=0.2,head_width=0.12",
                color=FLOW,
                lw=1.0,
                shrinkA=0,
                shrinkB=0,
            ),
        )


def path(coefs, dt=1e-4):
    """Integrate the path from the starting point until it leaves the subcell."""

    def f(p):
        return velocity(coefs, *p)

    p = np.array([0.0, BETA0])
    points = [p]
    while True:
        k1 = f(p)
        k2 = f(p + dt / 2 * k1)
        k3 = f(p + dt / 2 * k2)
        k4 = f(p + dt * k3)
        p = p + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if p[0] < 0 or p[1] < 0 or p[0] + p[1] > 1:
            return np.array(points)
        points.append(p)


def draw(ax, coefs):
    ax.fill([0, 1, 0], [0, 0, 1], color=FILL, lw=0)
    ax.plot([1, 0, 0], [0, 1, 0], color="0.6", lw=0.8)
    ax.plot([0, 1], [0, 0], color="black", lw=1.2)
    ax.text(0.5, -0.18, r"cell face, $\beta = 0$", ha="center", va="top", fontsize=FS)
    ax.text(
        0.66,
        0.66,
        r"$\gamma = 0$",
        ha="center",
        va="center",
        rotation=-45,
        fontsize=FS,
    )
    ax.text(-0.3, 0.5, r"$\alpha = 0$", ha="right", va="center", fontsize=FS)
    face_arrows(ax, coefs, (0, 0), (1, 0), (0, -1))
    face_arrows(ax, coefs, (0, 0), (0, 1), (-1, 0))
    face_arrows(ax, coefs, (1, 0), (0, 1), (1, 1))

    pts = path(coefs)
    ax.plot(*pts.T, color=PATH, lw=1.2)
    ax.annotate(
        "",
        xy=pts[-1],
        xytext=pts[-40],
        arrowprops=dict(arrowstyle="->", color=PATH, lw=1.2, shrinkA=0, shrinkB=0),
    )
    ax.plot(*pts[0], "o", color="black", ms=3)
    ax.set_xlim(-0.55, 1.2)
    ax.set_ylim(-0.3, 1.15)


with styles.USGSPlot():
    plt.rcParams["mathtext.fontset"] = "cm"
    fig, axes = plt.subplots(1, 3, figsize=(6.3, 2.3), constrained_layout=True)
    for ax, (letter, title, coefs) in zip(axes, PANELS):
        draw(ax, coefs)
        ax.set_aspect("equal")
        ax.axis("off")
        styles.heading(ax=ax, letter=letter, heading=title)

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernaryInternalFace.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernaryInternalFace.pdf")
