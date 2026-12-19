"""
Diagram of a particle that enters a triangular subcell through an internal face,
for the generalized Pollock's method used by the MODFLOW 6 PRT Model.

Panel A: without shear, the velocity across the face is the same all along it
Panel B: with shear, the velocity across the face changes sign along it, and the
particle turns and leaves through the face it entered

Both particles start at the same point with the same velocity. The gradients
w_aa and w_bb are zero, so the beta velocity is constant.
"""

import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

FILL = "#d6e4f2"
PATH = "#2166ac"
FLOW = "#e08214"
FS = 8

BETA0 = 0.8  # starting beta, on the face alpha = 0
VBETA = -1.0  # beta velocity
BTURN = 0.45  # beta at which the alpha velocity is zero, with shear
SHEAR = 4.9
VALPHA0 = SHEAR * (BETA0 - BTURN)  # starting alpha velocity
SCALE = 0.11  # arrow length per unit velocity


def draw(ax, shear):
    def valpha(beta):
        return VALPHA0 + shear * (beta - BETA0)

    ax.fill([0, 1, 0], [0, 0, 1], color=FILL, lw=0)
    ax.plot([1, 0, 0], [0, 1, 0], color="0.6", lw=0.8)
    ax.plot([0, 1], [0, 0], color="black", lw=1.2)
    arrow = dict(arrowstyle="->", color="black", lw=0.8)
    ax.annotate("", xy=(1.2, 0), xytext=(1, 0), arrowprops=arrow)
    ax.annotate("", xy=(0, 1.2), xytext=(0, 1), arrowprops=arrow)
    ax.text(1.22, 0, r"$\alpha$", ha="left", va="center", fontsize=FS)
    ax.text(0, 1.23, r"$\beta$", ha="center", va="bottom", fontsize=FS)
    ax.text(0.5, -0.05, r"cell face, $\beta = 0$", ha="center", va="top", fontsize=FS)
    ax.text(0.55, 0.53, r"$\gamma = 0$", ha="left", va="bottom", fontsize=FS)
    ax.text(-0.3, 0.5, r"$\alpha = 0$", ha="right", va="center", fontsize=FS)

    # velocity across the face alpha = 0, drawn outside the subcell
    for beta in (0.05, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85):
        length = SCALE * valpha(beta)
        if np.isclose(length, 0):
            continue
        tail, head = (-length, 0) if length > 0 else (0, length)
        ax.annotate(
            "",
            xy=(head, beta),
            xytext=(tail, beta),
            arrowprops=dict(
                arrowstyle="->,head_length=0.2,head_width=0.12",
                color=FLOW,
                lw=1.0,
                shrinkA=0,
                shrinkB=0,
            ),
        )

    # path, up to the face where the particle leaves
    t = np.linspace(0, -BETA0 / VBETA, 2001)
    beta = BETA0 + VBETA * t
    alpha = VALPHA0 * t + 0.5 * shear * VBETA * t**2
    out = (alpha < 0) | (1 - alpha - beta < 0)
    n = np.argmax(out)
    assert n > 0
    path = np.column_stack([alpha, beta])[:n]
    print(f"shear {shear}: leaves at alpha {path[-1][0]:.3f}, beta {path[-1][1]:.3f}")
    ax.plot(*path.T, color=PATH, lw=1.2)
    ax.annotate(
        "",
        xy=path[-1],
        xytext=path[-60],
        arrowprops=dict(arrowstyle="->", color=PATH, lw=1.2, shrinkA=0, shrinkB=0),
    )
    ax.plot(*path[0], "o", color="black", ms=3)
    ax.set_xlim(-0.55, 1.35)
    ax.set_ylim(-0.2, 1.4)


with styles.USGSPlot():
    plt.rcParams["mathtext.fontset"] = "cm"
    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.9), constrained_layout=True)
    panels = (("A", "Without shear", 0.0), ("B", "With shear", SHEAR))
    for ax, (letter, title, shear) in zip(axes, panels):
        draw(ax, shear)
        ax.set_aspect("equal")
        ax.axis("off")
        styles.heading(ax=ax, letter=letter, heading=title)

figpth = "../Figures"
fig.savefig(f"{figpth}/PRTTernaryInternalFace.pdf", dpi=300, bbox_inches="tight")
print(f"Saved {figpth}/PRTTernaryInternalFace.pdf")
