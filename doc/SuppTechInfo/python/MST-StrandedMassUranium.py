"""
Figure showing a uranium plume in an aquifer next to a river whose stage rises
each spring with snowmelt, with and without stranded mass.

The setting follows the 300 Area of the Hanford Site, Washington, next to the
Columbia River (Peterson and others, 2008; Zachara and others, 2012): a gravel
aquifer about 8 m thick below the low water table, a water table near 105 m
above sea level that rises about 2 m each spring, and uranium that sorbs on the
aquifer material. The uranium source has stopped, so the aquifer starts with a
uniform concentration and is flushed by water from the upland and the river.

The simulation starts at the spring peak, so the zone the water table moves
through starts with the same uranium as the water below it.

The model results are saved in the system temporary directory and reused, so
that the figure can be changed without running the models again. Run with
--rerun to run the models again; they are also run when the saved results are
missing or were made with different model settings.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"

# -- the aquifer, one row of cells from the river to the upland edge
NCOL = 120
DELR = 5.0  # m
DELC = 1.0  # m, a strip 1 m wide
TOP, BOT = 112.0, 97.0  # m above sea level
K = 2000.0  # m/d
POROSITY = 0.3
SY = 0.2
SS = 1.0e-5
ALPHA_L = 1.0  # m
# -- linear sorption of uranium
RHOB = 2000.0  # kg/m3
KD = 1.0e-3  # m3/kg, 1 mL/g
C0 = 100.0  # micrograms per liter

# -- the river stage, m above sea level
STAGE_LOW = 105.0
STAGE_RISE = 2.0
DAY_RISE, DAY_PEAK, DAY_LOW = 91, 166, 227  # April 1, mid-June, mid-August
RIVER_BOTTOM = 98.0
RIVER_COND = 1.0e4  # m2/d
# -- water entering from the upland edge, m3/d for the strip 1 m wide
QUPLAND = 2.4

NYEAR = 15
WELLS = (100.0, 300.0)  # distance of the wells from the river, m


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
    """Run the cross section; return times, heads, concentrations, stranded mass."""
    nper = 1 + 365 * NYEAR
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=str(MF6_EXE))
    # -- a steady first stress period at the spring peak, then one stress
    #    period per day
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
    dis = {"nlay": 1, "nrow": 1, "ncol": NCOL, "delr": DELR, "delc": DELC}
    dis.update(top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=STAGE_LOW + STAGE_RISE)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K)
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,
        ss=SS,
        sy=SY,
        steady_state={0: True},
        transient={1: True},
    )
    # -- the river is connected to the first column; its water has no uranium
    flopy.mf6.ModflowGwfriv(
        gwf,
        stress_period_data={
            k: [[(0, 0, 0), stage(k + DAY_PEAK), RIVER_COND, RIVER_BOTTOM, 0.0]]
            for k in range(nper)
        },
        auxiliary="CONCENTRATION",
        pname="RIVER",
    )
    # -- water from the upland enters the last column, with no uranium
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
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=C0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
    # -- a cross section one cell wide gains nothing from XT3D
    flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=True, alh=ALPHA_L, ath1=0.1 * ALPHA_L)
    kwargs = {
        "porosity": POROSITY,
        "sorption": "linear",
        "bulk_density": RHOB,
        "distcoef": KD,
    }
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
    conc = cf.get_alldata()[:, 0, 0, :]
    head = flopy.utils.HeadFile(ws / "f.hds").get_alldata()[:, 0, 0, :]
    strand = np.zeros(conc.shape)
    if not legacy:
        sf = flopy.utils.HeadFile(ws / "t.strand.bin", text="STRANDED")
        strand = sf.get_alldata()[:, 0, 0, :]
    return times, head, conc, strand


CASES = ("legacy", "stranded")
CACHE = Path(tempfile.gettempdir()) / "mf6-suptechinfo" / "MST-StrandedMassUranium.npz"
#: model settings stored with the results, so that stale results are not reused
SETTINGS = np.array(
    [
        NCOL,
        DELR,
        DELC,
        TOP,
        BOT,
        K,
        POROSITY,
        SY,
        SS,
        ALPHA_L,
        RHOB,
        KD,
        C0,
        STAGE_LOW,
        STAGE_RISE,
        DAY_RISE,
        DAY_PEAK,
        DAY_LOW,
        RIVER_BOTTOM,
        RIVER_COND,
        QUPLAND,
        NYEAR,
    ],
    dtype=float,
)


def run_models():
    """Run both cases and save the results the figure needs."""
    data = {"settings": SETTINGS}
    with tempfile.TemporaryDirectory() as tmp:
        for tag in CASES:
            ws = Path(tmp) / tag
            ws.mkdir()
            times, head, conc, strand = run_case(ws, tag == "legacy")
            data["times"] = times
            data[f"{tag}_head"] = head
            data[f"{tag}_conc"] = conc
            data[f"{tag}_strand"] = strand
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez(CACHE, **data)
    return data


data = None
if CACHE.exists() and "--rerun" not in sys.argv:
    data = dict(np.load(CACHE))
    if data["settings"].shape != SETTINGS.shape or not np.allclose(
        data["settings"], SETTINGS
    ):
        data = None
if data is None:
    data = run_models()
else:
    print(f"Using saved results in {CACHE}; run with --rerun to run the models")

times = data["times"]
head = data["stranded_head"]
xc = DELR * (np.arange(NCOL) + 0.5)
icol = [int(np.argmin(abs(xc - x))) for x in WELLS]
tyear = times / 365.0
# -- day of the year of each time; the simulation starts at the spring peak
doy = (times + DAY_PEAK) % 365


def uranium(tag):
    """Uranium in the aquifer: dissolved, sorbed, and stranded."""
    b = np.clip(data[f"{tag}_head"] - BOT, 0.0, TOP - BOT)
    mobile = (POROSITY + RHOB * KD) * b * DELR * DELC * data[f"{tag}_conc"]
    return mobile.sum(axis=1) + data[f"{tag}_strand"].sum(axis=1)


mass = {tag: 100.0 * uranium(tag) / uranium(tag)[0] for tag in CASES}
print(f"retardation factor {1.0 + RHOB * KD / POROSITY:.1f}")
print(f"water table {head.min():.2f} to {head.max():.2f} m")
for yr in (5, 10, NYEAR - 1):
    i = int(np.argmin(abs(tyear - yr)))
    print(
        f"uranium left after {yr:2d} years: without {mass['legacy'][i]:5.1f}"
        f" percent, with {mass['stranded'][i]:5.1f} percent"
    )
for x, j in zip(WELLS, icol):
    for tag in CASES:
        c = data[f"{tag}_conc"][:, j]
        print(f"well {x:3.0f} m {tag:8s} highest {c.max():6.1f}")
    # -- change in concentration during each spring rise, with stranded mass
    c = data["stranded_conc"][:, j]
    for yr in range(NYEAR - 1):
        i0 = int(np.flatnonzero((tyear > yr) & (doy == DAY_RISE))[0])
        i1 = int(np.flatnonzero((tyear > yr) & (doy == DAY_PEAK))[0])
        if c[i0] > 1.0 and c[i0] < 0.99 * C0:
            print(
                f"    spring of year {yr + 1:2d}: {c[i0]:5.1f} to {c[i1]:5.1f}"
                f" ({100.0 * (c[i1] / c[i0] - 1.0):+5.1f} percent)"
            )

figpth = Path(__file__).resolve().parent.parent / "Figures"
WATER, DRAINED = "#9ecae1", "#efe3c8"
COLORS = {"legacy": "#1f77b4", "stranded": "#d62728"}
LABELS = {"legacy": "Without stranded mass", "stranded": "With stranded mass"}
# -- the time the water table is above its low, shaded in the graphs
high = head[:, icol[0]] > STAGE_LOW + 0.05

with styles.USGSPlot():
    fig, axd = plt.subplot_mosaic(
        [["A"], ["B"], ["C"], ["D"], ["L"]],
        figsize=(6.8, 7.6),
        height_ratios=[0.9, 1.0, 1.0, 1.0, 0.16],
        layout="constrained",
    )
    # -- the cross section at the low and at the high water table
    ax = axd["A"]
    last = tyear > NYEAR - 2
    i_low = int(np.flatnonzero(last & (doy == 60))[0])  # March 1
    i_high = int(np.flatnonzero(last & (doy == DAY_PEAK))[0])
    wt_low, wt_high = head[i_low], head[i_high]
    xe = np.r_[0.0, DELR * np.arange(1, NCOL + 1)]
    lo, hi = np.r_[wt_low, wt_low[-1]], np.r_[wt_high, wt_high[-1]]
    ax.fill_between(xe, BOT, lo, step="post", color=WATER)
    ax.fill_between(xe, lo, TOP, step="post", color=DRAINED, zorder=0)
    ax.fill_between(
        xe,
        lo,
        hi,
        step="post",
        facecolor="none",
        edgecolor="#d95f02",
        hatch="////",
        lw=0.0,
        label="Zone the water table moves through",
    )
    for x0, color in ((xe[0], "#1f77b4"), (xe[-2], "#7f7f7f")):
        ax.add_patch(Rectangle((x0, BOT), DELR, TOP - BOT, fc=color, ec="none"))
    ax.plot(xc, wt_low, color="black", lw=1.2, label="Water table on March 1 (low)")
    ax.plot(
        xc, wt_high, color="black", lw=1.2, ls="--", label="Water table in mid-June"
    )
    for x in WELLS:
        ax.plot([x, x], [BOT, TOP], color="black", lw=1.0, ls=":", zorder=5)
        ax.plot(x, TOP, marker="v", color="black", ms=5, zorder=5)
        ax.text(x, TOP + 0.6, f"Well {x:.0f} m", ha="center", va="bottom", fontsize=7)
    ax.set_xlim(0.0, xe[-1])
    ax.set_ylim(BOT, TOP + 4.0)
    styles.xlabel(ax=ax, label="Distance from the river, in meters")
    styles.ylabel(ax=ax, label="Elevation, in\nmeters above\nsea level")
    styles.heading(ax=ax, letter="A")
    ax.plot([], [], color="#1f77b4", marker="s", ls="none", label="River cell")
    ax.plot([], [], color="#7f7f7f", marker="s", ls="none", label="Upland inflow cell")

    for k, (x, j) in zip("BC", zip(WELLS, icol)):
        ax = axd[k]
        ax.fill_between(
            tyear,
            0.0,
            1.0,
            where=high,
            transform=ax.get_xaxis_transform(),
            color="0.9",
            lw=0.0,
            label="Water table above its low",
        )
        for tag in CASES:
            ax.plot(
                tyear,
                data[f"{tag}_conc"][:, j],
                color=COLORS[tag],
                lw=1.0,
                label=LABELS[tag],
            )
        styles.ylabel(
            ax=ax, label=f"Uranium {x:.0f} m\nfrom the river,\nin micrograms\nper liter"
        )
        ax.set_ylim(0.0, None)
        styles.heading(ax=ax, letter=k)

    ax = axd["D"]
    for tag in CASES:
        ax.plot(tyear, mass[tag], color=COLORS[tag], lw=1.2)
    styles.ylabel(
        ax=ax, label="Uranium in the\naquifer, in percent\nof the starting mass"
    )
    ax.set_ylim(0.0, 105.0)
    styles.heading(ax=ax, letter="D")
    styles.xlabel(ax=ax, label="Time since the spring peak of the first year, in years")
    for k in "BCD":
        axd[k].set_xlim(0.0, NYEAR)
    for k in "BC":
        axd[k].tick_params(labelbottom=False)

    ax = axd["L"]
    ax.axis("off")
    handles, labels = [], []
    for k in "AB":
        h, lab = axd[k].get_legend_handles_labels()
        handles += h
        labels += lab
    styles.graph_legend(
        ax=ax,
        handles=handles,
        labels=labels,
        loc="center",
        ncol=3,
        fontsize=7,
        handlelength=2.5,
    )
    fig.align_ylabels([axd[k] for k in "ABCD"])
    fig.savefig(figpth / "MSTStrandedMassUranium.pdf")
print(f"Saved {figpth / 'MSTStrandedMassUranium.pdf'}")
