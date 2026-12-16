"""
Figure showing what the MST stranded mass option does for a cell that drains
completely and is deactivated for transport, with and without the option.

The water table falls below the bottom of the tested cell, stays there, and
returns, in one-day time steps. Water from the constant head has the starting
concentration, so the concentration of the cell should not change. With the
option, the mass its reservoirs hold is retained while the cell is inactive,
decaying only if the solute decays, and is returned when the cell is rewet.
Without it, the solute of the cell is lost when the cell goes dry.
"""

import shutil
import subprocess
import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"

NLAY, NROW, NCOL = 3, 1, 2
DELR = DELC = 100.0
TOP = 30.0
BOTM = [20.0, 10.0, 0.0]
POROSITY, SY, RHOB, KD, CINIT = 0.3, 0.15, 1600.0, 1.0e-4, 100.0
LAMBDA = 0.01
PERLEN = 10.0
NSTP = 10  # time steps per stress period

#: the water table falls below the bottom of the top layer and then returns
HEADS = [30.0, 22.0, 14.0, 5.0, 5.0, 14.0, 22.0, 30.0, 30.0]
DRY = -1.0e29


def build_model(ws, decay, legacy=False, nstp=NSTP):
    sim = flopy.mf6.MFSimulation(
        sim_name="d", version="mf6", exe_name=str(MF6_EXE), sim_ws=str(ws)
    )
    flopy.mf6.ModflowTdis(
        sim,
        time_units="DAYS",
        nper=len(HEADS),
        perioddata=[(PERLEN, nstp, 1.0)] * len(HEADS),
    )
    solver = {
        "complexity": "complex",
        "outer_dvclose": 1e-8,
        "inner_dvclose": 1e-9,
        "linear_acceleration": "bicgstab",
        "outer_maximum": 200,
        "inner_maximum": 300,
    }

    gwf = flopy.mf6.ModflowGwf(sim, modelname="f", save_flows=True)
    sim.register_ims_package(
        flopy.mf6.ModflowIms(sim, filename="f.ims", **solver), ["f"]
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    flopy.mf6.ModflowGwfic(gwf, strt=TOP)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        save_flows=True,
        save_saturation=True,
        icelltype=1,
        k=50.0,
        rewet_record=[("WETFCT", 1.0, "IWETIT", 1, "IHDWET", 0)],
        # -- rewet only from the cell below, so a cell beside the constant head
        #    does not switch between wet and dry within a time step
        wetdry=-1.0,
    )
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=1, ss=0.0, sy=SY, transient={0: True}, save_flows=True
    )
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            k: [[(NLAY - 1, 0, 1), h, CINIT]] for k, h in enumerate(HEADS)
        },
        auxiliary="CONCENTRATION",
        pname="CHD-1",
        save_flows=True,
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="f.hds",
        budget_filerecord="f.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname="t", save_flows=True)
    sim.register_ims_package(
        flopy.mf6.ModflowIms(sim, filename="t.ims", **solver), ["t"]
    )
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    flopy.mf6.ModflowGwtic(gwt, strt=CINIT)
    flopy.mf6.ModflowGwtadv(gwt)
    kwargs = {
        "porosity": POROSITY,
        "save_flows": True,
        "sorption": "linear",
        "bulk_density": RHOB,
        "distcoef": KD,
    }
    if legacy:
        kwargs.update(legacy_storage=True)
    else:
        kwargs.update(stranded_filerecord=[("t.strand.bin",)])
    if decay:
        kwargs.update(first_order_decay=True, decay=LAMBDA, decay_sorbed=LAMBDA)
    flopy.mf6.ModflowGwtmst(gwt, **kwargs)
    flopy.mf6.ModflowGwtssm(gwt, sources=[["CHD-1", "AUX", "CONCENTRATION"]])
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="t.ucn",
        budget_filerecord="t.cbc",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="f", exgmnameb="t")
    sim.write_simulation(silent=True)
    return sim


def run_case(tmp, tag, decay, legacy=False, nstp=NSTP):
    ws = Path(tmp) / tag
    shutil.rmtree(ws, ignore_errors=True)
    build_model(ws, decay, legacy, nstp)
    r = subprocess.run([str(MF6_EXE)], cwd=ws, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-1500:])
        raise RuntimeError(f"mf6 failed for {tag}")
    cf = flopy.utils.HeadFile(ws / "t.ucn", text="CONCENTRATION")
    times = np.array(cf.get_times())
    conc = np.array([cf.get_data(totim=t)[0, 0, 0] for t in times])
    hf = flopy.utils.HeadFile(ws / "f.hds")
    # -- heads in the column of the tested cell, one row per layer
    head = np.array([hf.get_data(totim=t)[:, 0, 0] for t in times])
    st = np.zeros(len(times))
    if not legacy:
        sf = flopy.utils.HeadFile(ws / "t.strand.bin", text="STRANDED")
        st = np.array([sf.get_data(totim=t)[0, 0, 0] for t in times])
    return times, head, conc, st


with tempfile.TemporaryDirectory() as tmp:
    times, head, conc, st = run_case(tmp, "nodecay", False)
    _, _, conc_d, st_d = run_case(tmp, "decay", True)
    _, _, conc_l, _ = run_case(tmp, "legacy", False, legacy=True)
    _, _, conc_d_l, _ = run_case(tmp, "legacydecay", True, legacy=True)
    # -- the same simulation with one time step of 10 days per stress period
    _, _, conc_10, _ = run_case(tmp, "nodecay10", False, nstp=1)

# -- the water table is the head in the highest layer that is not dry
dry = head[:, 0] < DRY
wt = np.array([h[h > DRY][0] for h in head])
print(f"the cell is dry for {dry.sum()} of {len(dry)} time steps")
print(
    f"stranded held   {st[dry][0] / 1e3:9.3f} -> {st[dry][-1] / 1e3:9.3f} kg (no decay)"
)
print(
    f"stranded decays {st_d[dry][0] / 1e3:9.3f} ->"
    f" {st_d[dry][-1] / 1e3:9.3f} kg (decay)"
)

wet = ~dry & (times > times[dry][-1])
print(
    f"after the cell is wet again: stranded {conc[wet][0]:.2f} -> {conc[-1]:.2f}, "
    f"legacy {conc_l[wet][0]:.2f} -> {conc_l[-1]:.2f}, "
    f"10-day steps {conc_10[-1]:.2f} g/m3"
)
print(
    f"with decay: stranded {conc_d[wet][0]:.2f}, legacy {conc_d_l[wet][0]:.2f};"
    f" before dry {conc_d[~dry][times[~dry] < times[dry][0]][-1]:.2f}"
)
ndry = times[dry][-1] - times[dry][0]
print(
    f"decay check: {st_d[dry][0] / 1e3:.3f} kg x exp(-{LAMBDA} x {ndry:.0f} d) ="
    f" {st_d[dry][0] * np.exp(-LAMBDA * ndry) / 1e3:.3f} kg"
)

# the cell has no head or concentration while it is inactive
hplot = np.where(dry, np.nan, head[:, 0])
# -- the water table below the tested cell, joined to the head in the cell at
#    the time steps on either side of the dry interval
below = dry | np.r_[dry[1:], False] | np.r_[False, dry[:-1]]
wtplot = np.where(below, wt, np.nan)
cplot = np.where(dry, np.nan, conc)
cplot_d = np.where(dry, np.nan, conc_d)
cplot_l = np.where(dry, np.nan, conc_l)
cplot_d_l = np.where(dry, np.nan, conc_d_l)
t0, t1 = times[dry][0] - PERLEN / NSTP, times[dry][-1]

figpth = Path(__file__).resolve().parent.parent / "Figures"

with styles.USGSPlot():
    fig, axd = plt.subplot_mosaic(
        [["A"], ["B"], ["C"], ["L"]],
        figsize=(6.8, 5.8),
        height_ratios=[1.0, 1.0, 1.0, 0.38],
        layout="constrained",
    )
    # -- the tested cell is dry between the vertical lines
    for k in "ABC":
        for t in (t0, t1):
            axd[k].axvline(t, color="0.4", lw=0.8, ls="-.", zorder=1)

    ax = axd["A"]
    ax.plot(times, hplot, color="black", lw=1.2, label="Water table in the tested cell")
    ax.plot(
        times,
        wtplot,
        color="black",
        lw=1.2,
        ls="--",
        label="Water table below the tested cell",
    )
    ax.axhline(BOTM[0], color="0.5", lw=0.8, ls=":", label="Bottom of the tested cell")
    ax.text(
        0.5 * (t0 + t1),
        BOTM[0] + 1.0,
        "Tested cell dry",
        ha="center",
        va="bottom",
        fontsize=7,
    )
    styles.ylabel(ax=ax, label="Water table elevation,\nin meters")
    ax.set_ylim(0.0, 34.0)
    styles.heading(ax=ax, letter="A")

    ax = axd["B"]
    for c, color, lab in (
        (cplot_l, "#1f77b4", "Without stranded mass"),
        (cplot, "#d62728", "With stranded mass"),
    ):
        ax.plot(times, c, color=color, lw=1.2, label=f"{lab}, without decay")
    for c, color, lab in (
        (cplot_d_l, "#1f77b4", "Without stranded mass"),
        (cplot_d, "#d62728", "With stranded mass"),
    ):
        ax.plot(times, c, color=color, lw=1.2, ls="--", label=f"{lab}, with decay")
    styles.ylabel(ax=ax, label="Concentration, in grams\nper cubic meter")
    ax.set_ylim(0.0, 1.1 * np.nanmax(cplot_l))
    styles.heading(ax=ax, letter="B")

    ax = axd["C"]
    ax.plot(times, st / 1000.0, color="#d62728", lw=1.2)
    ax.plot(times, st_d / 1000.0, color="#d62728", lw=1.2, ls="--")
    styles.ylabel(ax=ax, label="Stranded mass,\nin kilograms")
    styles.xlabel(ax=ax, label="Time, in days")
    # -- keep the zero line off the axis
    smax = st.max() / 1000.0
    ax.set_ylim(-0.05 * smax, 1.1 * smax)
    styles.heading(ax=ax, letter="C")
    for k in "ABC":
        axd[k].set_xlim(times[0] - 1.0, times[-1])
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
    handles.append(plt.Line2D([], [], color="0.4", lw=0.8, ls="-."))
    labels.append("Start and end of the dry interval")
    styles.graph_legend(
        ax=ax,
        handles=handles,
        labels=labels,
        loc="center",
        ncol=2,
        fontsize=7,
        handlelength=3.0,
    )

    fig.align_ylabels([axd["A"], axd["B"], axd["C"]])
    fig.savefig(figpth / "MSTStrandedMassDry.pdf")
print(f"Saved {figpth / 'MSTStrandedMassDry.pdf'}")
