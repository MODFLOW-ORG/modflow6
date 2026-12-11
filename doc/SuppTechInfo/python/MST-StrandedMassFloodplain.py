"""
Figure showing the age of groundwater in a floodplain aquifer whose water table
rises each spring with snowmelt, with and without stranded mass.

The setting follows the floodplain of the Colorado River at Rifle, Colorado
(Yabusaki and others, 2017): an aquifer about 6 m thick and 250 m wide, a low
water table about 3 m above its base, and a snowmelt rise of about 1.2 m from
April to a peak in June that recedes by August. Most of the water enters from
the upland side of the floodplain; river water enters during the spring rise.

Age is simulated as a solute produced at 1 day per day (zero-order production)
and is the time since the water entered the floodplain aquifer, so water from
the river and from the upland enters with an age of zero.
"""

import subprocess
import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"

# -- the floodplain, one row of cells from the river to the upland edge
NCOL = 50
DELR = 5.0  # m
DELC = 1.0  # m, a strip 1 m wide
TOP, BOT = 6.0, 0.0
K = 10.0  # m/d
POROSITY = 0.3
SY = 0.15
SS = 1.0e-5
ALPHA_L = 1.0  # m

# -- the river stage, m above the base of the aquifer
STAGE_LOW = 3.0
STAGE_RISE = 1.2
DAY_RISE, DAY_PEAK, DAY_LOW = 91, 166, 227  # April 1, mid-June, mid-August
RIVER_BOTTOM = 2.0  # m above the base of the aquifer
RIVER_COND = 100.0  # m2/d
# -- water entering from the upland edge, m3/d for the strip 1 m wide
QUPLAND = 0.06

NYEAR = 40
NSHOW = 3  # years shown in the figure, at the end of the simulation
WELLS = (25.0, 100.0)  # distance of the wells from the river, m


def stage(day):
    """River stage on a day of the year, a smooth snowmelt rise and fall."""
    d = day % 365
    if d <= DAY_RISE or d >= DAY_LOW:
        return STAGE_LOW
    if d <= DAY_PEAK:
        f = (d - DAY_RISE) / (DAY_PEAK - DAY_RISE)
    else:
        f = (DAY_LOW - d) / (DAY_LOW - DAY_PEAK)
    return STAGE_LOW + STAGE_RISE * 0.5 * (1.0 - np.cos(np.pi * f))


def run_case(ws, legacy):
    """Run the cross section; return times, heads, ages, and stranded mass."""
    nper = 1 + 365 * NYEAR
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6_EXE))
    # -- a steady first stress period, then one stress period per day
    flopy.mf6.ModflowTdis(
        sim,
        time_units="DAYS",
        nper=nper,
        perioddata=[(1.0, 1, 1.0)] * nper,
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="f")
    ims = flopy.mf6.ModflowIms(
        sim,
        complexity="simple",
        outer_dvclose=1e-8,
        inner_dvclose=1e-10,
        filename="f.ims",
    )
    sim.register_ims_package(ims, ["f"])
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOT
    )
    flopy.mf6.ModflowGwfic(gwf, strt=STAGE_LOW)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,
        ss=SS,
        sy=SY,
        steady_state={0: True},
        transient={1: True},
    )
    # -- the river is connected to the first column; its water is new
    flopy.mf6.ModflowGwfriv(
        gwf,
        stress_period_data={
            k: [[(0, 0, 0), stage(k), RIVER_COND, RIVER_BOTTOM, 0.0]]
            for k in range(nper)
        },
        auxiliary="CONCENTRATION",
        pname="RIVER",
        save_flows=True,
    )
    # -- water from the upland enters the last column
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data={0: [[(0, 0, NCOL - 1), QUPLAND, 0.0]]},
        auxiliary="CONCENTRATION",
        pname="UPLAND",
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="f.hds",
        budget_filerecord="f.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname="t")
    imst = flopy.mf6.ModflowIms(
        sim,
        complexity="simple",
        outer_dvclose=1e-8,
        inner_dvclose=1e-10,
        outer_maximum=200,
        inner_maximum=300,
        linear_acceleration="bicgstab",
        filename="t.ims",
    )
    sim.register_ims_package(imst, ["t"])
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=1, nrow=1, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOT
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
    # -- a cross section one cell wide gains nothing from XT3D
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=True, alh=ALPHA_L, ath1=0.1 * ALPHA_L)
    # -- a negative zero-order decay rate is production; 1 day per day
    kwargs = {"porosity": POROSITY, "zero_order_decay": True, "decay": -1.0}
    if legacy:
        kwargs.update(legacy_storage=True)
    else:
        kwargs.update(stranded_filerecord=[("t.strand.bin",)])
    flopy.mf6.ModflowGwtmst(gwt, **kwargs)
    flopy.mf6.ModflowGwtssm(
        gwt,
        sources=[
            ["RIVER", "AUX", "CONCENTRATION"],
            ["UPLAND", "AUX", "CONCENTRATION"],
        ],
    )
    flopy.mf6.ModflowGwtoc(
        gwt, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "ALL")]
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    r = subprocess.run([str(MF6_EXE)], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in r.stdout:
        print(r.stdout[-1500:])
        raise RuntimeError(f"mf6 failed in {ws}")

    cf = flopy.utils.HeadFile(ws / "t.ucn", text="CONCENTRATION")
    times = np.array(cf.get_times())
    age = cf.get_alldata()[:, 0, 0, :]
    head = flopy.utils.HeadFile(ws / "f.hds").get_alldata()[:, 0, 0, :]
    strand = np.zeros(age.shape)
    if not legacy:
        sf = flopy.utils.HeadFile(ws / "t.strand.bin", text="STRANDED")
        strand = sf.get_alldata()[:, 0, 0, :]
    # -- flow between the river and the aquifer, negative toward the river
    cbc = flopy.utils.CellBudgetFile(ws / "f.cbc")
    qriv = np.array([r["q"].sum() for r in cbc.get_data(text="RIV")])
    return times, head, age, strand, qriv


with tempfile.TemporaryDirectory() as tmp:
    results = {}
    for tag, legacy in (("legacy", True), ("stranded", False)):
        ws = Path(tmp) / tag
        ws.mkdir()
        results[tag] = run_case(ws, legacy)

times, head = results["stranded"][:2]
xc = DELR * (np.arange(NCOL) + 0.5)
icol = [int(np.argmin(abs(xc - x))) for x in WELLS]
show = times > times[-1] - 365 * NSHOW
tyear = (times[show] - times[show][0]) / 365.0

# -- check: over a year that repeats, the average age of the water leaving
#    through the river, weighted by its flow, equals the average volume of water
#    stored in the aquifer divided by that flow. The stored water includes the
#    water retained in the part of the aquifer that has drained.
area = DELR * DELC
retained = np.zeros(head.shape)
for i in range(1, head.shape[0]):
    dh = head[i] - head[i - 1]
    held = retained[i - 1] - (POROSITY - SY) * area * dh
    retained[i] = np.maximum(held, 0.0)
stored = (POROSITY * area * (head - BOT)).sum(axis=1) + retained.sum(axis=1)
year = times > times[-1] - 365
for tag in results:
    age, qriv = results[tag][2], results[tag][4]
    qout = np.where(qriv < 0.0, -qriv, 0.0)
    out_age = (qout * age[:, 0])[year].sum() / qout[year].sum()
    turnover = stored[year].sum() / qout[year].sum()
    print(
        f"{tag:9s} flow-weighted age of water reaching the river "
        f"{out_age / 365.0:6.3f} yr;  stored water / flow {turnover / 365.0:6.3f} yr"
    )

for x, j in zip(WELLS, icol):
    a0, a1 = results["legacy"][2][show, j], results["stranded"][2][show, j]
    print(
        f"well at {x:5.0f} m: head {head[show, j].min():5.2f}-"
        f"{head[show, j].max():5.2f} m"
        f"  age without {a0.min():7.1f}-{a0.max():7.1f} d"
        f"  with {a1.min():7.1f}-{a1.max():7.1f} d"
        f"  largest difference {np.abs(a1 - a0).max():6.1f} d"
    )
    d = a1 - a0
    doy = times[show] % 365
    print(
        f"    difference {d.min():6.1f}-{d.max():6.1f} d; largest on day of year "
        f"{doy[np.argmax(d)]:.0f}, smallest on day {doy[np.argmin(d)]:.0f}"
    )

figpth = Path(__file__).resolve().parent.parent / "Figures"
river = np.array([stage(int(t)) for t in times])
with styles.USGSPlot():
    fig, axd = plt.subplot_mosaic(
        [["A"], ["B"], ["C"], ["L"]],
        figsize=(6.8, 5.6),
        height_ratios=[0.8, 1.0, 1.0, 0.18],
        layout="constrained",
    )
    ax = axd["A"]
    ax.plot(tyear, river[show], color="0.6", lw=1.2, label="River stage")
    for (x, j), ls in zip(zip(WELLS, icol), ("-", "--")):
        ax.plot(
            tyear,
            head[show, j],
            color="black",
            lw=1.2,
            ls=ls,
            label=f"Water table {x:.0f} m from the river",
        )
    styles.ylabel(ax=ax, label="Elevation above the\nbase of the aquifer,\nin meters")
    ax.set_ylim(2.5, 4.5)
    styles.heading(ax=ax, letter="A")

    for k, (x, j) in zip("BC", zip(WELLS, icol)):
        ax = axd[k]
        ax.plot(
            tyear,
            results["legacy"][2][show, j] / 365.0,
            color="#1f77b4",
            lw=1.2,
            label="Age without stranded mass",
        )
        ax.plot(
            tyear,
            results["stranded"][2][show, j] / 365.0,
            color="#d62728",
            lw=1.2,
            label="Age with stranded mass",
        )
        styles.ylabel(ax=ax, label=f"Age {x:.0f} m from\nthe river, in years")
        # -- keep the lines off the axes
        ax.margins(y=0.08)
        styles.heading(ax=ax, letter=k)
    styles.xlabel(ax=axd["C"], label="Time, in years")
    for k in "ABC":
        axd[k].set_xlim(0.0, NSHOW)
    for k in "AB":
        axd[k].tick_params(labelbottom=False)

    # -- one explanation for all panels, below them
    ax = axd["L"]
    ax.axis("off")
    handles, labels = [], []
    for k in "AB":
        h, lab = axd[k].get_legend_handles_labels()
        handles += h
        labels += lab
    styles.graph_legend(
        ax=ax, handles=handles, labels=labels, loc="center", ncol=3, fontsize=7
    )
    fig.align_ylabels([axd[k] for k in "ABC"])
    fig.savefig(figpth / "MSTStrandedMassFloodplain.pdf")
print(f"Saved {figpth / 'MSTStrandedMassFloodplain.pdf'}")
