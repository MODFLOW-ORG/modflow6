"""
Figure showing what becomes of the solute of a single cell that a well drains
and then refills, with and without stranded mass.

A cell 1 m on a side, with a porosity of 0.3, linear sorption, and an initial
concentration of 100 g/m3, is drained from a water table of 0.75 m to 0.25 m in
one time step and refilled to 0.75 m with water that holds no solute in a
second. Four cases are run:

  A  LEGACY_STORAGE, porosity 0.3, specific yield 0.3
  B  stranded mass, porosity 0.3, specific yield 0.3
  C  LEGACY_STORAGE, porosity 0.3, specific yield 0.1
  D  stranded mass, porosity 0.3, specific yield 0.1

The concentration and the solute in the cell are written beside each diagram,
with the solute the well removes, the solute the cell should hold (the starting
solute less the solute the well removes), and the mass error.
"""

import subprocess
import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"

POROSITY = 0.3
BULK_DENSITY = 1600.0  # kg/m3
KD = 0.0005  # m3/kg
CINIT = 100.0  # g/m3
H0, H1 = 0.75, 0.25  # water table before and after draining, m
CASES = [
    ("A", "LEGACY_STORAGE, porosity 0.3, specific yield 0.3", 0.3, True),
    ("B", "Stranded mass, porosity 0.3, specific yield 0.3", 0.3, False),
    ("C", "LEGACY_STORAGE, porosity 0.3, specific yield 0.1", 0.1, True),
    ("D", "Stranded mass, porosity 0.3, specific yield 0.1", 0.1, False),
]

WATER = "#9ecae1"
DRAINED = "#efe3c8"
SOLID = "0.35"
HELD = "#d95f02"
SEED = 20261210  # the scatter of sorbate is the same every time
DOTS_PER_GRAM = 0.5  # dots drawn per gram of sorbate


def run_case(ws, sy, legacy):
    """Drain and refill the cell; return heads, concentrations, stranded mass."""
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6_EXE))
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0)] * 2)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    ims = flopy.mf6.ModflowIms(
        sim, outer_dvclose=1e-10, inner_dvclose=1e-12, filename="f.ims"
    )
    sim.register_ims_package(ims, ["f"])
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=sy, transient={0: True})
    q = sy * (H0 - H1)
    flopy.mf6.ModflowGwfwel(
        gwf, stress_period_data={0: [((0, 0, 0), -q)], 1: [((0, 0, 0), q)]}
    )
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="f.hds", saverecord=[("HEAD", "ALL")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    imst = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-10,
        inner_dvclose=1e-12,
        linear_acceleration="bicgstab",
        filename="t.ims",
    )
    sim.register_ims_package(imst, ["t"])
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=1, nrow=1, ncol=1, delr=1.0, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowGwtic(gwt, strt=CINIT)
    flopy.mf6.ModflowGwtadv(gwt)
    kwargs = dict(
        porosity=POROSITY,
        sorption="linear",
        bulk_density=BULK_DENSITY,
        distcoef=KD,
    )
    if legacy:
        kwargs.update(legacy_storage=True)
    else:
        kwargs.update(stranded_filerecord=[("t.strand.bin",)])
    flopy.mf6.ModflowGwtmst(gwt, **kwargs)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(
        gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "ALL")]
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    r = subprocess.run([str(MF6_EXE)], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in r.stdout:
        print(r.stdout[-1500:])
        raise RuntimeError(f"mf6 failed in {ws}")

    head = np.r_[H0, flopy.utils.HeadFile(ws / "f.hds").get_alldata().ravel()]
    conc = np.r_[
        CINIT,
        flopy.utils.HeadFile(ws / "t.ucn", text="CONCENTRATION").get_alldata().ravel(),
    ]
    strand = np.zeros(3)
    if not legacy:
        sf = flopy.utils.HeadFile(ws / "t.strand.bin", text="STRANDED")
        strand[1:] = sf.get_alldata().ravel()
    # solute below the water table, dissolved and sorbed, for a cell of 1 m2
    mass = conc * head * (POROSITY + BULK_DENSITY * KD)
    # the well removes water at the concentration at the end of the first time
    # step and adds water that holds no solute
    allowed = np.r_[mass[0], mass[0] - q * conc[1], mass[0] - q * conc[1]]
    return head, conc, strand, mass, allowed


def sorbate_dots(ax, x, y0, y1, grams, color, rng):
    """Dots spread through an interval, in proportion to its sorbate."""
    n = round(grams * DOTS_PER_GRAM)
    if n == 0 or y1 - y0 < 0.02:
        return
    xs = rng.uniform(x + 0.06, x + 0.94, n)
    ys = rng.uniform(y0 + 0.02, y1 - 0.02, n)
    ax.plot(xs, ys, marker="o", ms=1.8, color=color, ls="none", zorder=6)


def draw_cell(ax, x, wt, conc, held_top, retained, strand_sorbed, rng):
    """One cell 1 m on a side, drawn to scale."""
    ax.add_patch(Rectangle((x, 0.0), 1.0, wt, fc=WATER, ec="none", zorder=2))
    ax.add_patch(Rectangle((x, wt), 1.0, 1.0 - wt, fc=DRAINED, ec="none", zorder=2))
    if retained:
        # water retained in the interval that drained
        ax.add_patch(
            Rectangle(
                (x, wt),
                1.0,
                held_top - wt,
                fc="none",
                ec=WATER,
                lw=0.0,
                hatch="////",
                zorder=3,
            )
        )
    ax.add_patch(Rectangle((x, 0.0), 1.0, 1.0, fc="none", ec="black", lw=0.8, zorder=7))
    ax.plot([x, x + 1.0], [wt, wt], color="black", lw=0.8, zorder=7)
    sorbed = BULK_DENSITY * KD * conc * wt
    sorbate_dots(ax, x, 0.0, wt, sorbed, SOLID, rng)
    if strand_sorbed > 0.0:
        sorbate_dots(ax, x, wt, held_top, strand_sorbed, HELD, rng)


def label(k, conc, mass, strand, allowed, removed):
    lines = [f"C = {conc:.0f} g/m$^3$", f"Solute {mass:.1f} g"]
    if strand > 0.05:
        lines.append(f"Stranded {strand:.1f} g")
    if k == 1:
        lines.append(f"Pumped out {removed:.1f} g")
    if k == 1:
        # the starting solute less the solute the well removes
        start = allowed + removed
        lines.append(f"Should hold {start:.1f} \u2212 {removed:.1f} = {allowed:.1f} g")
    elif k == 2:
        lines.append(f"Should hold {allowed:.1f} g")
    # error relative to the solute the cell should hold
    diff = mass + strand - allowed
    if abs(diff) > 0.05:
        sign = "+" if diff > 0.0 else "\u2212"
        lines.append(f"Mass error {sign}{abs(diff):.1f} g")
    return "\n".join(lines)


results = {}
with tempfile.TemporaryDirectory() as tmp:
    for letter, _, sy, legacy in CASES:
        ws = Path(tmp) / letter
        ws.mkdir()
        results[letter] = run_case(ws, sy, legacy)

for letter, heading, sy, legacy in CASES:
    head, conc, strand, mass, allowed = results[letter]
    print(
        f"{letter} {heading:52s} head {np.round(head, 3)}  C {np.round(conc, 1)}  "
        f"solute {np.round(mass, 2)}  stranded {np.round(strand, 2)}  "
        f"allowed {np.round(allowed, 2)}"
    )

figpth = Path(__file__).resolve().parent.parent / "Figures"
XCELL = (0.0, 3.1, 6.2)  # left edge of each diagram, m
STATES = ("Start", "Drained", "Refilled")

with styles.USGSPlot():
    fig, axd = plt.subplot_mosaic(
        [["A"], ["B"], ["C"], ["D"], ["L"]],
        figsize=(6.8, 6.0),
        height_ratios=[1.0, 1.0, 1.0, 1.0, 0.22],
        layout="constrained",
    )
    rng = np.random.default_rng(SEED)
    for letter, heading, sy, legacy in CASES:
        ax = axd[letter]
        head, conc, strand, mass, allowed = results[letter]
        retained = sy < POROSITY
        for k, x in enumerate(XCELL):
            # the drained interval holds retained water and, with stranded
            # mass, the sorbate it held when it drained
            drained = k == 1
            strand_sorbed = 0.0
            if drained and not legacy:
                strand_sorbed = BULK_DENSITY * KD * conc[0] * (H0 - head[k])
            draw_cell(
                ax,
                x,
                head[k],
                conc[k],
                H0,
                retained and drained,
                strand_sorbed,
                rng,
            )
            removed = allowed[0] - allowed[1]
            ax.text(x + 0.5, 1.06, STATES[k], ha="center", va="bottom", fontsize=7)
            ax.text(
                x + 1.1,
                0.5,
                label(k, conc[k], mass[k], strand[k], allowed[k], removed),
                ha="left",
                va="center",
                fontsize=7,
                linespacing=1.3,
            )
        ax.set_xlim(-0.1, 8.9)
        ax.set_ylim(-0.05, 1.22)
        ax.set_aspect("equal")
        ax.axis("off")
        styles.heading(ax=ax, letter=letter, heading=heading)

    ax = axd["L"]
    ax.axis("off")
    handles = [
        Rectangle((0, 0), 1, 1, fc=WATER, ec="black", lw=0.8),
        Rectangle((0, 0), 1, 1, fc=DRAINED, ec="black", lw=0.8),
        Rectangle((0, 0), 1, 1, fc=DRAINED, ec=WATER, lw=0.8, hatch="////"),
        plt.Line2D([], [], marker="o", ms=3.0, color=SOLID, ls="none"),
        plt.Line2D([], [], marker="o", ms=3.0, color=HELD, ls="none"),
    ]
    labels = [
        "Saturated part of the cell",
        "Drained part of the cell",
        "Water retained in the drained interval",
        "Sorbate below the water table",
        "Sorbate held as stranded mass",
    ]
    styles.graph_legend(
        ax=ax, handles=handles, labels=labels, loc="center", ncol=3, fontsize=7
    )

    fig.savefig(figpth / "MSTStrandedMassSingleCell.pdf")
print(f"Saved {figpth / 'MSTStrandedMassSingleCell.pdf'}")
