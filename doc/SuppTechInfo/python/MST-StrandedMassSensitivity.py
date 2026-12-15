"""
Figure showing how the stranded mass, the difference in concentration with and
without stranded mass, and the mass error without it depend on the specific
yield and on the distribution coefficient, for one cell whose water table is
raised and lowered by a sinusoidal head in the cell next to it.

The retained water volume is the change in the mobile water volume less the
water released to storage, so the option is controlled by the specific yield
relative to the porosity, and the sorbed part by the distribution coefficient.
Each case is run for 40 cycles with the option off and on. The upper graphs show
the largest stranded mass and the largest difference in concentration between
the two runs in the first cycle; the lower graphs show the mass error of the
run without the option after 10 and 40 cycles. All are percentages, so that
they share an axis.

The results are saved in the system temporary directory and reused, so that the
figure can be changed without running the models again. Run with --rerun to run
the models again; they are also run when the saved results are missing or were
made with different settings.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"

TOP, BOTM = 40.0, 0.0
DELR = DELC = 100.0
VCELL = DELR * DELC * (TOP - BOTM)
POROSITY = 0.3
RHOB = 1600.0
CINIT = 100.0

PERLEN = 1.0
NCYCLE = 40
NPER = NCYCLE * 100
TCYCLE = 100.0
HMEAN, HAMP = 24.0, 14.0

#: specific yields, from above the porosity, where the error changes sign,
#: downward
SY_VALUES = [0.40, 0.35, 0.30, 0.25, 0.20, 0.15, 0.10, 0.05]
#: distribution coefficients, from no sorption upward
KD_VALUES = [0.0, 2.5e-5, 5.0e-5, 1.0e-4, 2.0e-4, 4.0e-4]
SY_BASE = 0.15
KD_BASE = 1.0e-4
#: the specific yield sweep omits sorption, so that it isolates the water
#: retained against drainage and shows it vanish where the two are equal
KD_SY_SWEEP = 0.0


def head_schedule():
    """Sinusoidal head in the constant head cell, one value per stress period."""
    t = np.arange(1, NPER + 1) * PERLEN
    h = HMEAN + HAMP * np.sin(2.0 * np.pi * t / TCYCLE)
    return np.concatenate(([h[0]], h))


def build_model(ws, sy, kd, stranded):
    hds = head_schedule()
    sim = flopy.mf6.MFSimulation(
        sim_name="s", version="mf6", exe_name=str(MF6_EXE), sim_ws=str(ws)
    )
    flopy.mf6.ModflowTdis(
        sim, time_units="DAYS", nper=len(hds), perioddata=[(PERLEN, 1, 1.0)] * len(hds)
    )
    solver = {
        "complexity": "simple",
        "outer_dvclose": 1e-9,
        "inner_dvclose": 1e-10,
        "linear_acceleration": "bicgstab",
    }

    gwf = flopy.mf6.ModflowGwf(
        sim, modelname="f", save_flows=True, newtonoptions="NEWTON"
    )
    sim.register_ims_package(
        flopy.mf6.ModflowIms(sim, filename="f.ims", **solver), ["f"]
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=2, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hds[0])
    flopy.mf6.ModflowGwfnpf(
        gwf, save_flows=True, save_saturation=True, icelltype=1, k=100.0
    )
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=sy, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={k: [[(0, 0, 1), h, 0.0]] for k, h in enumerate(hds)},
        auxiliary="CONCENTRATION",
        pname="CHD-1",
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
        gwt, nlay=1, nrow=1, ncol=2, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    flopy.mf6.ModflowGwtic(gwt, strt=CINIT)
    kwargs = {"porosity": POROSITY, "save_flows": True}
    if kd > 0.0:
        kwargs.update(sorption="linear", bulk_density=RHOB, distcoef=kd)
    if stranded:
        kwargs.update(stranded_filerecord=[("t.strand.bin",)])
    else:
        kwargs.update(legacy_storage=True)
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


def run_case(tmp, tag, sy, kd, stranded):
    ws = Path(tmp) / tag
    build_model(ws, sy, kd, stranded)
    r = subprocess.run([str(MF6_EXE)], cwd=ws, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-1500:])
        raise RuntimeError(f"mf6 failed for {tag}")
    c = flopy.utils.HeadFile(ws / "t.ucn", text="CONCENTRATION").get_alldata()
    c = c[:, 0, 0, 0]
    h = flopy.utils.HeadFile(ws / "f.hds").get_alldata()[:, 0, 0, 0]
    s = np.zeros(c.shape)
    if stranded:
        sf = flopy.utils.HeadFile(ws / "t.strand.bin", text="STRANDED")
        s = sf.get_alldata()[:, 0, 0, 0]
    # -- solute of the tested cell: dissolved, sorbed, and stranded
    sat = np.clip((h - BOTM) / (TOP - BOTM), 0.0, 1.0)
    m = VCELL * sat * (POROSITY + RHOB * kd) * c + s
    return c, s, m


def sweep(tmp, values, vary):
    """Stranded mass, concentration difference, and mass error, in percent."""
    mass, conc, err10, err40 = [], [], [], []
    for i, v in enumerate(values):
        sy = v if vary == "sy" else SY_BASE
        kd = v if vary == "kd" else KD_SY_SWEEP
        c_off, _, m_off = run_case(tmp, f"{vary}{i}off", sy, kd, False)
        c_on, s_on, m_on = run_case(tmp, f"{vary}{i}on", sy, kd, True)
        # mass of the tested cell when the simulation starts
        sat0 = (head_schedule()[0] - BOTM) / (TOP - BOTM)
        m0 = VCELL * sat0 * (POROSITY + RHOB * kd) * CINIT
        # -- the stranded mass and the concentration difference over the first
        #    cycle, which the error that builds up over later cycles leaves out
        first = slice(0, int(TCYCLE / PERLEN) + 1)
        mass.append(100.0 * s_on[first].max() / m0)
        conc.append(100.0 * np.abs(c_on[first] - c_off[first]).max() / CINIT)
        # -- the mass is compared at the same point of every cycle, when the
        #    head returns to its starting value; index 0 is the end of the
        #    first day, which the water table spends still
        i10, i40 = 10 * 100, NCYCLE * 100
        err10.append(100.0 * (m_off[i10] - m_off[0]) / m_off[0])
        err40.append(100.0 * (m_off[i40] - m_off[0]) / m_off[0])
        err_on = 100.0 * np.abs(m_on - m_on[0]).max() / m_on[0]
        print(
            f"  {vary}={v:<9.3g} stranded {mass[-1]:6.2f} %"
            f"  difference {conc[-1]:6.2f} %"
            f"  error after 10, 40 cycles {err10[-1]:7.2f} {err40[-1]:7.2f} %"
            f"  largest error with stranded mass {err_on:.1e} %"
        )
    return np.array(mass), np.array(conc), np.array(err10), np.array(err40)


CACHE = (
    Path(tempfile.gettempdir()) / "mf6-suptechinfo" / "MST-StrandedMassSensitivity.npz"
)
#: settings stored with the results, so that stale results are not reused
SETTINGS = np.array(
    [TOP, BOTM, DELR, POROSITY, RHOB, CINIT, PERLEN, NCYCLE, TCYCLE, HMEAN, HAMP]
    + SY_VALUES
    + KD_VALUES
    + [SY_BASE, KD_SY_SWEEP],
    dtype=float,
)
KEYS = ("mass", "conc", "e10", "e40")

data = None
if CACHE.exists() and "--rerun" not in sys.argv:
    data = dict(np.load(CACHE))
    if data["settings"].shape != SETTINGS.shape or not np.allclose(
        data["settings"], SETTINGS
    ):
        data = None
if data is None:
    data = {"settings": SETTINGS}
    with tempfile.TemporaryDirectory() as tmp:
        print("specific yield:")
        for k, v in zip(KEYS, sweep(tmp, SY_VALUES, "sy")):
            data[f"sy_{k}"] = v
        print("distribution coefficient:")
        for k, v in zip(KEYS, sweep(tmp, KD_VALUES, "kd")):
            data[f"kd_{k}"] = v
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez(CACHE, **data)
else:
    print(f"Using saved results in {CACHE}; run with --rerun to run the models")
sy_mass, sy_conc, sy_e10, sy_e40 = (data[f"sy_{k}"] for k in KEYS)
kd_mass, kd_conc, kd_e10, kd_e40 = (data[f"kd_{k}"] for k in KEYS)

figpth = Path(__file__).resolve().parent.parent / "Figures"

#: line styles: red and blue for the stranded mass and the concentration
#: difference; black and gray for the mass error after 40 and 10 cycles
STYLE = {
    "mass": {"color": "#d62728", "marker": "o", "label": "Largest stranded mass"},
    "conc": {
        "color": "#1f77b4",
        "marker": "s",
        "label": "Largest difference in concentration",
    },
    "e10": {
        "color": "0.55",
        "marker": "^",
        "label": "Mass error after 10 cycles, without stranded mass",
    },
    "e40": {
        "color": "black",
        "marker": "D",
        "label": "Mass error after 40 cycles, without stranded mass",
    },
}
SY_LABEL = "Specific yield divided by porosity\n(no sorption)"
KD_LABEL = (
    "Distribution coefficient, in units of\n"
    r"$1 \times 10^{-4}$ cubic meters per kilogram"
    "\n(specific yield half the porosity)"
)


def panel(ax, x, series, letter):
    """Plot several percentages against one quantity."""
    for key, y in series.items():
        ax.plot(x, y, ms=3.5, lw=1.2, **STYLE[key])
    ax.axhline(0.0, color="0.5", lw=0.6, zorder=0)
    lo = min(0.0, min(y.min() for y in series.values()))
    hi = max(y.max() for y in series.values())
    pad = 0.06 * (hi - lo)
    # -- keep points at zero off the axis
    ax.set_ylim(lo - pad, hi + pad)
    styles.heading(ax=ax, letter=letter)


with styles.USGSPlot():
    fig, axd = plt.subplot_mosaic(
        [["A", "B"], ["C", "D"], ["L", "L"]],
        figsize=(6.8, 6.2),
        height_ratios=[1.0, 1.0, 0.2],
        layout="constrained",
    )
    ratio = np.array(SY_VALUES) / POROSITY
    kd = np.array(KD_VALUES) * 1.0e4
    panel(axd["A"], ratio, {"mass": sy_mass, "conc": sy_conc}, "A")
    panel(axd["B"], kd, {"mass": kd_mass, "conc": kd_conc}, "B")
    panel(axd["C"], ratio, {"e10": sy_e10, "e40": sy_e40}, "C")
    panel(axd["D"], kd, {"e10": kd_e10, "e40": kd_e40}, "D")
    for k in "AC":
        axd[k].set_xlim(0.10, 1.40)
    # -- which side of the axis has the specific yield below the porosity,
    #    in the empty band of each graph: above the zero line at the bottom
    #    of A, and at the top of C
    for k, y, va in (("A", 0.08, "bottom"), ("C", 0.96, "top")):
        # -- the specific yield equals the porosity on this line
        axd[k].axvline(1.0, color="0.5", lw=0.6, ls=":", zorder=0)
        for x, ha, txt in (
            (0.02, "left", r"$S_y < \theta$"),
            (0.98, "right", r"$S_y > \theta$"),
        ):
            axd[k].text(
                x,
                y,
                txt,
                transform=axd[k].transAxes,
                ha=ha,
                va=va,
                fontsize=8,
                color="0.3",
            )
    for k in "BD":
        axd[k].set_xlim(-0.2, 4.2)
    for k in "AB":
        axd[k].tick_params(labelbottom=False)
    styles.xlabel(ax=axd["C"], label=SY_LABEL)
    styles.xlabel(ax=axd["D"], label=KD_LABEL)
    styles.ylabel(
        ax=axd["A"],
        label="Percentage of the initial mass\nor of the initial concentration",
    )
    styles.ylabel(ax=axd["C"], label="Mass error, in percent\nof the initial mass")
    fig.align_ylabels([axd["A"], axd["C"]])

    # -- one explanation for all panels, below them
    ax = axd["L"]
    ax.axis("off")
    handles, labels = [], []
    for k in "AC":
        h, lab = axd[k].get_legend_handles_labels()
        handles += h
        labels += lab
    styles.graph_legend(
        ax=ax, handles=handles, labels=labels, loc="center", ncol=2, fontsize=7
    )

    fig.savefig(figpth / "MSTStrandedMassSensitivity.pdf")
print(f"Saved {figpth / 'MSTStrandedMassSensitivity.pdf'}")
