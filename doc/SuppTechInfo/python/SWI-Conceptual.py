"""Generate the conceptual cross section of a sharp freshwater-saltwater
interface in a coastal aquifer, for the Seawater Intrusion (SWI) Package
chapter of the MODFLOW 6 Supplemental Technical Information document.

The figure defines the variables used in the chapter: freshwater head h^f,
saltwater head h^s, interface elevation zeta, aquifer top Z_T and bottom Z_B,
and the freshwater and saltwater zone thicknesses b^f and b^s. Elevations are
measured from a common datum. The geometry is schematic; the interface depth
is not drawn to the Ghyben-Herzberg scale.

Written to ../Figures/SWIConceptual.pdf.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
from flopy.plot import styles

figpth = os.path.join(os.path.dirname(__file__), "..", "Figures")

# colors shared with SWI-VerticalRestriction.py and SWI-Complementarity.py
C_FRESH = "#4a90d9"
C_SALT = "#3aa6a0"
C_FRESH_DK = "#1f5fa8"
C_SALT_DK = "#1c6b66"
C_LINE = "0.2"

XMIN, XMAX = 0.0, 10.0
XC = 3.5  # coastline
SEA = 5.0  # sea level
ZB = 1.5  # aquifer bottom
DATUM = 0.0
GH = 2.0  # schematic interface depth per unit freshwater head above sea level


def water_table(x):
    return SEA + 2.2 * np.sqrt(np.clip((x - XC) / (XMAX - XC), 0.0, None))


def land(x):
    return water_table(x) + 1.4 * np.clip((x - XC) / (XMAX - XC), 0.0, None) ** 0.8


def interface(x):
    return np.maximum(SEA - GH * (water_table(x) - SEA), ZB)


def seafloor(x):
    s = np.clip(x / XC, 0.0, 1.0)
    return 2.1 + (SEA - 2.1) * s**2


def varrow(ax, x, y0, y1, color="k", lw=1.0):
    ax.annotate(
        "",
        xy=(x, y1),
        xytext=(x, y0),
        arrowprops=dict(arrowstyle="<|-|>", color=color, lw=lw, mutation_scale=7),
        zorder=8,
    )


def dashed(ax, x0, x1, y):
    ax.plot([x0, x1], [y, y], color=C_LINE, lw=0.8, ls="--", zorder=6)


def make_figure():
    xs = np.linspace(XMIN, XC, 200)
    xl = np.linspace(XC, XMAX, 400)

    with styles.USGSPlot():
        fig, ax = plt.subplots(figsize=(7.0, 4.0))

        # sea, saltwater beneath the sea floor, and the two zones on land
        ax.fill_between(xs, seafloor(xs), SEA, color=C_SALT, alpha=0.18, lw=0)
        ax.fill_between(xs, ZB, seafloor(xs), color=C_SALT, alpha=0.34, lw=0)
        ax.fill_between(xl, ZB, interface(xl), color=C_SALT, alpha=0.34, lw=0)
        ax.fill_between(
            xl, interface(xl), water_table(xl), color=C_FRESH, alpha=0.34, lw=0
        )

        # boundaries
        ax.plot(xs, seafloor(xs), color=C_LINE, lw=1.2)
        ax.plot(xl, land(xl), color=C_LINE, lw=1.2)
        ax.plot([XMIN, XC], [SEA, SEA], color=C_FRESH_DK, lw=1.2)
        ax.plot(xl, water_table(xl), color=C_FRESH_DK, lw=1.4)
        ax.plot(xl, interface(xl), color=C_SALT_DK, lw=1.6)
        ax.plot([XMIN, XMAX], [ZB, ZB], color=C_LINE, lw=1.2)
        ax.plot([XMIN, XMAX], [DATUM, DATUM], color=C_LINE, lw=0.8)

        # water-table symbols
        for x, y in ((1.0, SEA), (9.0, float(water_table(9.0)))):
            ax.plot(x, y + 0.17, marker="v", ms=7, mfc="white", mec=C_FRESH_DK, mew=1.0)
            for dy, half in ((-0.12, 0.16), (-0.24, 0.1)):
                ax.plot(
                    [x - half, x + half], [y + dy, y + dy], color=C_FRESH_DK, lw=0.8
                )

        # zone and boundary labels
        ax.text(1.4, 4.0, "sea", ha="center", va="center", color=C_SALT_DK)
        ax.text(8.0, 5.7, "freshwater", ha="center", va="center", color=C_FRESH_DK)
        ax.text(2.6, 2.4, "saltwater", ha="center", va="center", color=C_SALT_DK)
        ax.text(8.3, 7.3, "water table", ha="center", va="top", fontsize=7.5)
        ax.text(8.5, 8.3, "land surface", ha="right", va="bottom", fontsize=7.5)
        ax.text(7.55, 2.3, "interface", ha="left", va="center", fontsize=7.5)
        ax.annotate(
            "",
            xy=(7.05, float(interface(7.05))),
            xytext=(7.5, 2.3),
            arrowprops=dict(arrowstyle="-", color=C_LINE, lw=0.6),
        )
        ax.text(9.9, ZB + 0.08, "aquifer bottom", ha="right", va="bottom", fontsize=7.5)
        ax.text(9.9, DATUM + 0.08, "datum", ha="right", va="bottom", fontsize=7.5)

        # variables at a point x0, measured from the datum
        x0 = 5.6
        hf0 = float(water_table(x0))
        z0 = float(interface(x0))
        zt0 = float(land(x0))
        xa = {"hs": 4.95, "zb": 5.35, "zeta": 6.35, "hf": 6.8, "zt": 7.25}
        xb = x0 + 0.36  # zone-thickness arrows, beside the piezometers

        # two piezometers open at the interface at the point x0 and carried
        # above land surface: one filled with saltwater, which stands at h^s,
        # and one filled with freshwater, which stands at h^f
        hs = SEA + 0.12
        w = 0.055  # half width of a tube
        xps = x0 - 0.08  # saltwater piezometer
        xpf = x0 + 0.08  # freshwater piezometer
        ztube = zt0 + 0.35
        for xp, level, color in ((xps, hs, C_SALT), (xpf, hf0, C_FRESH)):
            zb = z0  # both tubes open at the elevation of the circled point
            ax.fill_between(
                [xp - w, xp + w], zb, level, color=color, alpha=0.85, lw=0, zorder=6
            )
            ax.fill_between(
                [xp - w, xp + w], level, ztube, color="white", lw=0, zorder=6
            )
            for xe in (xp - w, xp + w):
                ax.plot([xe, xe], [zb, ztube], color=C_LINE, lw=0.8, zorder=7)

        dashed(ax, xa["hs"] - 0.1, xps - w, hs)
        dashed(ax, x0, xa["zeta"] + 0.1, z0)
        dashed(ax, xpf + w, xa["hf"] + 0.1, hf0)
        dashed(ax, xpf + w, xa["zt"] + 0.1, zt0)
        ax.plot(x0, z0, "o", ms=5, mfc="white", mec=C_SALT_DK, mew=1.2, zorder=9)

        varrow(ax, xa["hs"], DATUM, hs)
        varrow(ax, xa["zb"], DATUM, ZB)
        varrow(ax, xa["zeta"], DATUM, z0)
        varrow(ax, xa["hf"], DATUM, hf0)
        varrow(ax, xa["zt"], DATUM, zt0)
        varrow(ax, xb, ZB, z0, color=C_SALT_DK)
        varrow(ax, xb, z0, hf0, color=C_FRESH_DK)

        lab = dict(ha="left", va="center", fontsize=9)
        ax.text(xa["hs"] + 0.05, 0.75, r"$h^{s}$", **lab)
        ax.text(xa["zb"] + 0.05, 0.75, r"$Z_{B}$", **lab)
        ax.text(xa["zeta"] + 0.05, 0.75, r"$\zeta$", **lab)
        ax.text(xa["hf"] + 0.05, 0.75, r"$h^{f}$", **lab)
        ax.text(xa["zt"] + 0.05, 0.75, r"$Z_{T}$", **lab)
        ax.text(xb + 0.05, ZB + 0.25 * (z0 - ZB), r"$b^{s}$", color=C_SALT_DK, **lab)
        ax.text(xb + 0.05, 0.5 * (z0 + hf0), r"$b^{f}$", color=C_FRESH_DK, **lab)

        # axes indicator
        ax.annotate(
            "",
            xy=(0.25, 0.95),
            xytext=(0.25, 0.25),
            arrowprops=dict(arrowstyle="-|>", color=C_LINE, lw=0.8),
        )
        ax.annotate(
            "",
            xy=(1.15, 0.25),
            xytext=(0.25, 0.25),
            arrowprops=dict(arrowstyle="-|>", color=C_LINE, lw=0.8),
        )
        ax.text(0.25, 1.0, r"$z$", ha="center", va="bottom", fontsize=8)
        ax.text(1.2, 0.25, r"$x$", ha="left", va="center", fontsize=8)

        ax.set_xlim(XMIN, XMAX)
        ax.set_ylim(DATUM - 0.1, 8.9)
        ax.axis("off")
        fig.tight_layout()

    fpth = os.path.join(figpth, "SWIConceptual.pdf")
    fig.savefig(fpth)
    print(f"saved {fpth}")
    plt.close(fig)


def main():
    make_figure()


if __name__ == "__main__":
    main()
