"""Generate the conceptual figure that illustrates the complementarity
condition used by the ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange, for
the Seawater Intrusion (SWI) Package chapter of the MODFLOW 6 Supplemental
Technical Information document.

Each panel shows a cell n (right) and a neighboring cell m (left) of the same
layer. Cell m holds freshwater over saltwater in panels A and C and only
freshwater in panel B.

  A) Present: cell n holds saltwater; its saltwater balance governs (F = 0).
  B) Absent: cell n holds no saltwater; the interface is held at the cell
     bottom, which sets an auxiliary saltwater head h^b. No saltwater enters
     the cell (b >= 0).
  C) Reappearing: saltwater flows from cell m into the empty cell n. Net
     inflow (b < 0) is not allowed in the empty state, so a saltwater zone
     forms and the saltwater balance governs again.

Written to ../Figures/SWIComplementarity.pdf.
"""

import os

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from flopy.plot import styles

figpth = os.path.join(os.path.dirname(__file__), "..", "Figures")

# colors shared with SWI-VerticalRestriction.py
C_FRESH = "#4a90d9"
C_SALT = "#3aa6a0"
C_FRESH_DK = "#1f5fa8"
C_SALT_DK = "#1c6b66"

W = 2.0  # cell width
XM0, XM1 = 0.0, W  # neighboring cell m
XN0, XN1 = W, 2.0 * W  # cell n
YB, YT = 0.0, 4.0  # cell bottom and top
ZM = 2.2  # interface in cell m


def rect(ax, x0, x1, y0, y1, color):
    if y1 <= y0:
        return
    ax.add_patch(
        mpatches.Rectangle(
            (x0, y0), x1 - x0, y1 - y0, fc=color, ec="none", alpha=0.34, zorder=1
        )
    )


def draw_cells(ax, zn, zm=ZM):
    """cell m with its interface at zm, cell n with its interface at zn"""
    rect(ax, XM0, XM1, zm, YT, C_FRESH)
    rect(ax, XM0, XM1, YB, zm, C_SALT)
    rect(ax, XN0, XN1, zn, YT, C_FRESH)
    rect(ax, XN0, XN1, YB, zn, C_SALT)
    for x0, x1 in ((XM0, XM1), (XN0, XN1)):
        ax.add_patch(
            mpatches.Rectangle(
                (x0, YB), x1 - x0, YT - YB, fc="none", ec="0.3", lw=1.2, zorder=4
            )
        )
    ax.plot([XM0, XM1], [zm, zm], color=C_SALT_DK, lw=1.6, zorder=5)
    ax.plot([XN0, XN1], [zn, zn], color=C_SALT_DK, lw=1.6, zorder=5)
    ax.text(0.5 * (XM0 + XM1), YT + 0.15, "cell $m$", ha="center", va="bottom")
    ax.text(0.5 * (XN0 + XN1), YT + 0.15, "cell $n$", ha="center", va="bottom")
    ax.text(
        XM0 - 0.1,
        0.5 * (zm + YT),
        "fresh",
        ha="right",
        va="center",
        fontsize=7.5,
        color=C_FRESH_DK,
    )
    if zm > YB:
        ax.text(
            XM0 - 0.1,
            0.5 * (YB + zm),
            "salt",
            ha="right",
            va="center",
            fontsize=7.5,
            color=C_SALT_DK,
        )


def base(ax, letter, title, lines):
    styles.heading(ax=ax, letter=letter, heading=title)
    y = YB - 0.35
    for txt in lines:
        ax.text(XN0, y, txt, ha="center", va="top", fontsize=7.5, color="0.2")
        y -= 0.5
    ax.set_xlim(XM0 - 0.9, XN1 + 0.3)
    ax.set_ylim(YB - 1.9, YT + 0.6)
    ax.set_aspect("equal", "box")
    ax.axis("off")


def salt_arrow(ax, x0, x1, y):
    ax.annotate(
        "",
        xy=(x1, y),
        xytext=(x0, y),
        arrowprops=dict(arrowstyle="->", color=C_SALT_DK, lw=2.0),
        zorder=7,
    )


def panel_A(ax):
    zn = 1.4
    draw_cells(ax, zn)
    salt_arrow(ax, XM1 - 0.7, XN0 + 0.7, 0.6)
    ax.text(
        XN1 + 0.08,
        zn,
        r"$\zeta_n$",
        ha="left",
        va="center",
        fontsize=8,
        color=C_SALT_DK,
    )
    base(
        ax,
        "A",
        "saltwater present",
        [r"$a_n>0$: interface above the bottom", r"$b_n=0$: saltwater balance governs"],
    )


def panel_B(ax):
    zn = YB
    draw_cells(ax, zn, zm=YB)
    ax.plot([XM0, XN1], [YB, YB], color=C_SALT_DK, lw=3.0, zorder=6)
    ax.text(
        XN1 + 0.08,
        YB + 0.05,
        r"$\zeta_n=Z_{B}$",
        ha="left",
        va="bottom",
        fontsize=8,
        color=C_SALT_DK,
    )
    ax.text(
        0.5 * (XN0 + XN1),
        2.0,
        "no\nsaltwater",
        ha="center",
        va="center",
        fontsize=7.5,
        color=C_FRESH_DK,
    )
    base(
        ax,
        "B",
        "saltwater absent",
        [
            r"$a_n=0$: $h^{s}_n=h^{b}_n$, an auxiliary head",
            r"$b_n\geq0$: no net saltwater inflow",
        ],
    )


def panel_C(ax):
    zn = 0.25
    draw_cells(ax, zn)
    salt_arrow(ax, XM1 - 0.7, XN0 + 0.7, 0.6)
    ax.text(
        XN1 + 0.08,
        zn,
        r"$\zeta_n$",
        ha="left",
        va="center",
        fontsize=8,
        color=C_SALT_DK,
    )
    base(
        ax,
        "C",
        "saltwater reappears",
        [r"inflow would give $b_n<0$", "zone forms; balance governs again"],
    )


def make_figure():
    with styles.USGSPlot():
        fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.0))
        panel_A(axes[0])
        panel_B(axes[1])
        panel_C(axes[2])
        fig.tight_layout()

    fpth = os.path.join(figpth, "SWIComplementarity.pdf")
    fig.savefig(fpth)
    print(f"saved {fpth}")
    plt.close(fig)


def main():
    make_figure()


if __name__ == "__main__":
    main()
