"""
Figure showing the effect of the MST stranded mass option on a cell with an
oscillating water table.

A single active cell is drained and rewetted by a sinusoidal head in the cell
next to it, for one cycle. Four transport simulations are run on the same flow
field:

  base      no sorption, without stranded mass
  basesm    no sorption, with stranded mass
  sorb      sorption, without stranded mass
  sorbsm    sorption, with stranded mass

The figure shows the water table, the concentration, and the mass error over
the cycle. MST-StrandedMassSensitivity.py runs the same cell for 40 cycles.
"""

import re
import subprocess
import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"

# ---------------------------------------------------------------------------
# Problem parameters
# ---------------------------------------------------------------------------
TOP, BOTM = 40.0, 0.0
DELR = DELC = 100.0
AREA = DELR * DELC
VCELL = AREA * (TOP - BOTM)
POROSITY = 0.3
SY = 0.15
RHOB = 1600.0
KD = 1.0e-4
CINIT = 100.0
DECAY = 5.0e-3

PERLEN = 1.0
NPER = 400
TCYCLE = 100.0
HMEAN, HAMP = 24.0, 14.0


def head_schedule():
    """Sinusoidal head in the constant head cell, one value per stress period.

    The first period holds the water table still, which lets the saturation of
    the previous time step initialize before any mass is stranded.
    """
    t = np.arange(1, NPER + 1) * PERLEN
    h = HMEAN + HAMP * np.sin(2.0 * np.pi * t / TCYCLE)
    return np.concatenate(([h[0]], h))


def build_model(ws, sorption, decay, stranded):
    name = "sm"
    gwfname, gwtname = "gwf-" + name, "gwt-" + name
    hds = head_schedule()

    sim = flopy.mf6.MFSimulation(
        sim_name=name, version="mf6", exe_name=str(MF6_EXE), sim_ws=str(ws)
    )
    flopy.mf6.ModflowTdis(
        sim, time_units="DAYS", nper=len(hds), perioddata=[(PERLEN, 1, 1.0)] * len(hds)
    )

    imsgwf = flopy.mf6.ModflowIms(
        sim,
        complexity="simple",
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        linear_acceleration="bicgstab",
        filename=f"{gwfname}.ims",
    )
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=gwfname, save_flows=True, newtonoptions="NEWTON"
    )
    sim.register_ims_package(imsgwf, [gwfname])
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=2, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hds[0])
    flopy.mf6.ModflowGwfnpf(
        gwf, save_flows=True, save_saturation=True, icelltype=1, k=100.0
    )
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=SY, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={k: [[(0, 0, 1), h, 0.0]] for k, h in enumerate(hds)},
        auxiliary="CONCENTRATION",
        pname="CHD-1",
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwfname}.hds",
        budget_filerecord=f"{gwfname}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname=gwtname, save_flows=True)
    imsgwt = flopy.mf6.ModflowIms(
        sim,
        complexity="simple",
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        linear_acceleration="bicgstab",
        filename=f"{gwtname}.ims",
    )
    sim.register_ims_package(imsgwt, [gwtname])
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=1, nrow=1, ncol=2, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    flopy.mf6.ModflowGwtic(gwt, strt=CINIT)

    kwargs = {"porosity": POROSITY, "save_flows": True}
    if sorption:
        kwargs.update(sorption="linear", bulk_density=RHOB, distcoef=KD)
    if decay:
        kwargs.update(first_order_decay=True, decay=DECAY, decay_sorbed=DECAY)
    if stranded:
        kwargs.update(stranded_filerecord=[(f"{gwtname}.strand.bin",)])
    else:
        kwargs.update(legacy_storage=True)
    flopy.mf6.ModflowGwtmst(gwt, **kwargs)

    flopy.mf6.ModflowGwtssm(gwt, sources=[["CHD-1", "AUX", "CONCENTRATION"]])
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord=f"{gwtname}.ucn",
        budget_filerecord=f"{gwtname}.cbc",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowGwfgwt(
        sim,
        exgtype="GWF6-GWT6",
        exgmnamea=gwfname,
        exgmnameb=gwtname,
        filename=f"{name}.gwfgwt",
    )
    sim.write_simulation(silent=True)
    return sim


#: largest percent discrepancy of the model budget in each case, over the time
#: steps in which more than 1 g/d of solute enters or leaves the model
DISCREPANCY = {}


def budget_discrepancy(ws):
    """Largest rate discrepancy in time steps where more than 1 g/d moves.

    In the remaining time steps almost no solute moves, and the percentage is
    a ratio of numbers near zero.
    """
    text = (ws / "gwt-sm.lst").read_text()
    worst = 0.0
    for block in text.split("BUDGET FOR ENTIRE MODEL")[1:]:
        block = block[:4000]
        disc = re.findall(r"PERCENT DISCREPANCY\s*=\s*([-+0-9.Ee]+)", block)
        total_in = re.findall(r"TOTAL IN\s*=\s*([-+0-9.Ee]+)", block)
        if abs(float(total_in[1])) > 1.0:
            worst = max(worst, abs(float(disc[1])))
    return worst


def run_case(tmp, tag, sorption, decay, stranded):
    ws = Path(tmp) / tag
    build_model(ws, sorption, decay, stranded)
    r = subprocess.run([str(MF6_EXE)], cwd=ws, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        raise RuntimeError(f"mf6 failed for case {tag}")
    DISCREPANCY[tag] = budget_discrepancy(ws)

    conc = flopy.utils.HeadFile(ws / "gwt-sm.ucn", text="CONCENTRATION")
    times = np.array(conc.get_times())
    c = np.array([conc.get_data(totim=t).flatten()[0] for t in times])
    head = flopy.utils.HeadFile(ws / "gwf-sm.hds")
    h = np.array([head.get_data(totim=t).flatten()[0] for t in times])
    s = None
    if stranded:
        sf = flopy.utils.HeadFile(ws / "gwt-sm.strand.bin", text="STRANDED")
        s = np.array([sf.get_data(totim=t).flatten()[0] for t in times])
    return times, h, c, s, case_mass(ws, times, sorption, stranded)


def case_mass(ws, times, sorption, stranded):
    """Solute mass of the tested cell, dissolved, sorbed, and stranded.

    The tested cell exchanges no solute with its neighbor, so the storage
    terms are the only process that can change this quantity.
    """
    conc = flopy.utils.HeadFile(ws / "gwt-sm.ucn", text="CONCENTRATION")
    head = flopy.utils.HeadFile(ws / "gwf-sm.hds")
    sf = None
    if stranded:
        sf = flopy.utils.HeadFile(ws / "gwt-sm.strand.bin", text="STRANDED")
    fac = POROSITY + (RHOB * KD if sorption else 0.0)
    m = np.zeros(times.shape, dtype=float)
    for i, t in enumerate(times):
        c = conc.get_data(totim=t).flatten()[0]
        h = head.get_data(totim=t).flatten()[0]
        sat = min(max((h - BOTM) / (TOP - BOTM), 0.0), 1.0)
        m[i] = VCELL * sat * fac * c
        if sf is not None:
            m[i] = m[i] + float(sf.get_data(totim=t).flatten()[0])
    return m


CASES = [
    ("base", False, False, "Without stranded mass", "#1f77b4", "-"),
    ("basesm", False, True, "With stranded mass", "#d62728", "-"),
    ("sorb", True, False, "Without stranded mass, sorption", "#1f77b4", "--"),
    ("sorbsm", True, True, "With stranded mass, sorption", "#d62728", "--"),
]
LOOKUP = {tag: (label, color, ls) for tag, _, _, label, color, ls in CASES}

NCYCLE = 1
NSHOW = 1  # cycles shown
NPER = NCYCLE * int(TCYCLE / PERLEN)

results = {}
with tempfile.TemporaryDirectory() as tmp:
    for tag, sorb, sm, *_ in CASES:
        results[tag] = run_case(tmp, tag, sorb, False, sm)
        print(f"ran {tag}")

times = results["base"][0]
heads = results["base"][1]
show = times <= NSHOW * TCYCLE
# -- the mass is compared at the same point of every cycle, when the head
#    returns to its starting value


def mass_error(tag):
    """Change in the solute mass of the tested cell, percent of the start."""
    m = results[tag][4]
    return 100.0 * (m - m[0]) / m[0]


figpth = Path(__file__).resolve().parent.parent / "Figures"
legend_kwargs = {
    "fontsize": 7,
    "handlelength": 3.0,
    "framealpha": 0.9,
    "edgecolor": "0.7",
}

with styles.USGSPlot():
    fig, axd = plt.subplot_mosaic(
        [["A"], ["B"], ["C"], ["L"]],
        figsize=(6.8, 5.6),
        height_ratios=[0.7, 1.0, 1.0, 0.2],
        layout="constrained",
    )

    ax = axd["A"]
    ax.plot(times[show], heads[show], color="black", lw=1.2)
    styles.ylabel(ax=ax, label="Water table\nelevation, in meters")
    ax.set_ylim(BOTM, TOP)
    styles.heading(ax=ax, letter="A")

    ax = axd["B"]
    for tag, *_ in CASES:
        label, color, ls = LOOKUP[tag]
        ax.plot(
            times[show], results[tag][2][show], color=color, ls=ls, lw=1.2, label=label
        )
    styles.ylabel(ax=ax, label="Concentration, in grams\nper cubic meter")
    cmax = max(results[tag][2][show].max() for tag in LOOKUP)
    ax.set_ylim(0.0, 1.1 * cmax)
    styles.heading(ax=ax, letter="B")

    ax = axd["C"]
    ax.axhline(0.0, color="0.5", lw=0.6)
    for tag, *_ in CASES:
        label, color, ls = LOOKUP[tag]
        ax.plot(times[show], mass_error(tag)[show], color=color, ls=ls, lw=1.2)
    styles.ylabel(ax=ax, label="Mass error, in percent\nof the starting mass")
    styles.xlabel(ax=ax, label="Time, in days")
    styles.heading(ax=ax, letter="C")
    for k in "ABC":
        axd[k].set_xlim(0.0, NSHOW * TCYCLE)
    for k in "AB":
        axd[k].tick_params(labelbottom=False)

    # -- one explanation for all panels, below them
    ax = axd["L"]
    ax.axis("off")
    h, lab = axd["B"].get_legend_handles_labels()
    styles.graph_legend(
        ax=ax, handles=h, labels=lab, loc="center", ncol=2, fontsize=7, handlelength=3.0
    )
    fig.align_ylabels([axd[k] for k in "ABC"])
    fig.savefig(figpth / "MSTStrandedMassOscillation.pdf")
print(f"Saved {figpth / 'MSTStrandedMassOscillation.pdf'}")

# -- summary numbers quoted in the chapter text
for tag, *_ in CASES:
    label = LOOKUP[tag][0]
    c = results[tag][2][show]
    s = results[tag][3]
    smax = "n/a" if s is None else f"{s[show].max() / 1000.0:9.1f} kg"
    e = mass_error(tag)[show]
    print(
        f"{label:34s} discrepancy {DISCREPANCY[tag]:.2f} %  c_max={c.max():7.1f}  "
        f"strand_max={smax}  error min={e.min():6.1f} % max={e.max():6.1f} % "
        f"end={e[-1]:6.1f} %"
    )
