"""Generate the figures of the pit-mining example in the Transient Active Cell
(TAC) Package chapter of the MODFLOW 6 Supplemental Technical Information
document.

A cross section through an unconfined aquifer is excavated in four one-year
lifts, with drains on the walls and floor of the pit acting as seepage faces.
The lower two lifts are then backfilled, the drains are removed, and a lake is
made active in the open upper part of the pit, which fills over 30 years. The
backfill is given a higher hydraulic conductivity, specific yield, and specific
storage than the aquifer with the TVK and TVS Utilities; a second simulation
keeps the aquifer properties in the backfill for comparison.

Figures written to ../Figures:
  TACPitGeometry.pdf   - the cross section, lifts, backfill, drains, and lake
  TACPitWaterTable.pdf - water table at the end of each lift and of recovery
  TACPitTimeSeries.pdf - drain discharge, lake stage, and head near the pit
Numbers quoted in the chapter are printed.
"""

import tempfile
from pathlib import Path

import flopy
import flopy.plot.styles as styles
import matplotlib.pyplot as plt
import numpy as np

MF6_EXE = Path(__file__).resolve().parent.parent.parent.parent / "bin" / "mf6"
FIGPTH = Path(__file__).resolve().parent.parent / "Figures"

# grid: a cross section 1,525 m long and 50 m thick
NLAY, NCOL = 10, 61
DELR, DELC = 25.0, 25.0
TOP = 50.0
BOTM = [TOP - 5.0 * (k + 1) for k in range(NLAY)]

# aquifer and backfill properties
K_AQ, SY_AQ, SS_AQ = 5.0, 0.15, 1.0e-5
K_BF, SY_BF, SS_BF = 50.0, 0.30, 1.0e-4
RECH = 5.0e-4  # recharge (m/d)
HBOUND = 45.0  # constant head at both ends (m)

# the pit: lift i (0 to 3) removes two layers, one column narrower each side
LIFTS = [
    [(2 * i + kk, j) for kk in (0, 1) for j in range(20 + i, 41 - i)] for i in range(4)
]
BACKFILL = LIFTS[2] + LIFTS[3]
OPEN_PIT = LIFTS[0] + LIFTS[1]

# stress periods: steady state, four lifts of one year, then backfill and
# 30 years of recovery
PERIODS = [(1.0, 1, 1.0)] + [(365.0, 12, 1.0)] * 4 + [(10950.0, 120, 1.04)]
NPER = len(PERIODS)
IBACKFILL = 5
OBS_CELL = (9, 15)  # bottom layer, 112.5 m from the edge of the pit


def neighbors(k, j):
    for kk, jj in ((k, j - 1), (k, j + 1), (k - 1, j), (k + 1, j)):
        if 0 <= kk < NLAY and 0 <= jj < NCOL:
            yield kk, jj


def seepage_faces(excavated):
    """Drains on the active cells beside and below the excavated cells."""
    drains = {}
    for k, j in excavated:
        for kk, jj in neighbors(k, j):
            if (kk, jj) in excavated:
                continue
            # a wall drains to its bottom, the floor to its top (the pit floor)
            elev = BOTM[kk] if kk == k else (TOP if kk == 0 else BOTM[kk - 1])
            drains[(kk, jj)] = min(elev, drains.get((kk, jj), elev))
    return [[(k, 0, j), elev, 1000.0] for (k, j), elev in sorted(drains.items())]


def lake_connections():
    """Vertical connections to the pit floor, horizontal ones to the walls."""
    conn = []
    floor = {}
    for k, j in OPEN_PIT:
        floor[j] = max(floor.get(j, -1), k)
    for j, k in sorted(floor.items()):
        conn.append([(k + 1, 0, j), "VERTICAL", 0.0, 0.0, 0.0, 0.0])
    for k, j in OPEN_PIT:
        for jj in (j - 1, j + 1):
            if (k, jj) not in OPEN_PIT and (k + 1, jj) not in OPEN_PIT:
                top = TOP if k == 0 else BOTM[k - 1]
                conn.append([(k, 0, jj), "HORIZONTAL", BOTM[k], top, DELR / 2, DELC])
    return [[0, i, c[0], c[1], 1.0, *c[2:]] for i, c in enumerate(conn)]


def build(ws, backfill_properties):
    name = "pit"
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name=str(MF6_EXE))
    flopy.mf6.ModflowTdis(sim, nper=NPER, perioddata=PERIODS, time_units="days")
    flopy.mf6.ModflowIms(
        sim,
        complexity="COMPLEX",
        outer_maximum=300,
        outer_dvclose=1e-6,
        inner_dvclose=1e-8,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=name, newtonoptions="NEWTON UNDER_RELAXATION"
    )
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=NLAY, nrow=1, ncol=NCOL, delr=DELR, delc=DELC, top=TOP, botm=BOTM
    )
    npf = flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=K_AQ)
    flopy.mf6.ModflowGwfic(gwf, strt=HBOUND)
    sto = flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,
        ss=SS_AQ,
        sy=SY_AQ,
        steady_state={0: True},
        transient={1: True},
    )
    if backfill_properties:
        cells = [(k, 0, j) for k, j in BACKFILL]
        npf.tvk.initialize(perioddata={IBACKFILL: [[c, "K", K_BF] for c in cells]})
        sto.tvs.initialize(
            perioddata={
                IBACKFILL: [[c, "SY", SY_BF] for c in cells]
                + [[c, "SS", SS_BF] for c in cells]
            }
        )
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [(k, 0, j), HBOUND] for k in range(NLAY) for j in (0, NCOL - 1)
        ],
    )
    flopy.mf6.ModflowGwfrch(
        gwf, stress_period_data=[[(0, 0, j), RECH] for j in range(NCOL)]
    )

    drn = {}
    excavated = []
    for i, lift in enumerate(LIFTS):
        excavated += lift
        drn[i + 1] = seepage_faces(set(excavated))
    drn[IBACKFILL] = []
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, save_flows=True)

    conn = lake_connections()
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        implicit=True,
        save_flows=True,
        packagedata=[[0, 30.0, len(conn)]],
        connectiondata=conn,
        perioddata={
            0: [[0, "STATUS", "INACTIVE"]],
            IBACKFILL: [[0, "STATUS", "ACTIVE"], [0, "RAINFALL", RECH]],
        },
    )
    lak.obs.initialize(continuous={"pit.lak.obs.csv": [("stage", "stage", 1)]})

    tac = {
        i + 1: [[(k, 0, j), "INACTIVE"] for k, j in lift]
        for i, lift in enumerate(LIFTS)
    }
    tac[IBACKFILL] = [[(k, 0, j), "HEADNEIGHBOR"] for k, j in BACKFILL]
    flopy.mf6.ModflowGwftac(gwf, perioddata=tac)

    flopy.mf6.ModflowUtlobs(
        gwf,
        continuous={"pit.obs.csv": [("hobs", "head", (OBS_CELL[0], 0, OBS_CELL[1]))]},
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        printrecord=[("BUDGET", "LAST")],
    )
    sim.write_simulation(silent=True)
    success, _ = sim.run_simulation(silent=True)
    assert success, f"simulation failed in {ws}"
    return gwf


def results(ws):
    ws = Path(ws)
    hds = flopy.utils.HeadFile(ws / "pit.hds")
    cbc = flopy.utils.CellBudgetFile(ws / "pit.cbc")
    times = np.array(hds.get_times())
    kstpkper = hds.get_kstpkper()
    drn = np.array(
        [cbc.get_data(text="DRN", kstpkper=kk)[0]["q"].sum() for kk in kstpkper]
    )
    added = np.array(
        [
            cbc.get_data(text="DATA-TAC", kstpkper=kk)[0]["VOLADDED"].sum()
            for kk in kstpkper
        ]
    )
    removed = np.array(
        [
            cbc.get_data(text="DATA-TAC", kstpkper=kk)[0]["VOLREMOVED"].sum()
            for kk in kstpkper
        ]
    )
    stage = np.genfromtxt(ws / "pit.lak.obs.csv", delimiter=",", names=True)
    hobs = np.genfromtxt(ws / "pit.obs.csv", delimiter=",", names=True)
    return {
        "hds": hds,
        "times": times,
        "kstpkper": kstpkper,
        "drn": -drn,
        "added": added,
        "removed": removed,
        "stage": stage,
        "hobs": hobs,
    }


def water_table(h):
    """Highest wet head in each column."""
    wt = np.full(NCOL, np.nan)
    for j in range(NCOL):
        for k in range(NLAY):
            if abs(h[k, 0, j]) < 1e29 and h[k, 0, j] > BOTM[k]:
                wt[j] = h[k, 0, j]
                break
    return wt


def draw_cells(ax, cells, color):
    x = np.arange(NCOL + 1) * DELR
    for k, j in cells:
        ztop = TOP if k == 0 else BOTM[k - 1]
        ax.add_patch(
            plt.Rectangle(
                (x[j], BOTM[k]), DELR, ztop - BOTM[k], facecolor=color, edgecolor="none"
            )
        )


def draw_grid(ax):
    for k in range(NLAY + 1):
        ax.axhline(TOP if k == 0 else BOTM[k - 1], color="0.6", lw=0.3)
    for xx in np.arange(NCOL + 1) * DELR:
        ax.axvline(xx, color="0.85", lw=0.2)
    ax.set_xlim(0, NCOL * DELR)
    ax.set_ylim(0, TOP)
    ax.set_ylabel("Elevation, in meters")


def plot_geometry():
    with styles.USGSPlot():
        fig, axes = plt.subplots(
            2, 1, figsize=(6.8, 5.0), sharex=True, constrained_layout=True
        )
        ax = axes[0]
        greys = ["#f0f0f0", "#d9d9d9", "#bdbdbd", "#969696"]
        for i, lift in enumerate(LIFTS):
            draw_cells(ax, lift, greys[i])
            xm = np.mean([j for _, j in lift]) * DELR + DELR / 2
            ax.text(
                xm,
                BOTM[2 * i + 1] + 5.0,
                f"Lift {i + 1}",
                ha="center",
                va="center",
                fontsize=7,
            )
        draw_grid(ax)
        styles.heading(ax, letter="A", heading="Excavation in four lifts")
        ax = axes[1]
        draw_cells(ax, BACKFILL, "#c7a26a")
        draw_cells(ax, OPEN_PIT, "#9ecae1")
        ax.text(30.5 * DELR, 20.0, "Backfill", ha="center", va="center", fontsize=7)
        ax.text(30.5 * DELR, 36.0, "Lake", ha="center", va="center", fontsize=7)
        draw_grid(ax)
        ax.set_xlabel("Distance, in meters")
        styles.heading(ax, letter="B", heading="After backfill of lifts 3 and 4")
        fig.align_labels()
        fig.savefig(FIGPTH / "TACPitGeometry.pdf")
        plt.close(fig)


def plot_water_table(res):
    with styles.USGSPlot():
        fig, ax = plt.subplots(figsize=(6.8, 3.2), constrained_layout=True)
        xc = (np.arange(NCOL) + 0.5) * DELR
        hds = res["backfill"]["hds"]
        kk = res["backfill"]["kstpkper"]
        ends = [max(k for k in kk if k[1] == p) for p in range(NPER)]
        labels = [
            "Before excavation",
            "End of lift 1",
            "End of lift 2",
            "End of lift 3",
            "End of lift 4",
            "30 years after backfill",
        ]
        for p, label in zip(range(NPER), labels):
            ax.plot(
                xc, water_table(hds.get_data(kstpkper=ends[p])), label=label, lw=1.0
            )
        h = res["original"]["hds"].get_data(kstpkper=ends[-1])
        ax.plot(
            xc,
            water_table(h),
            "k:",
            lw=1.0,
            label="30 years after backfill,\nbackfill with aquifer properties",
        )
        pit_x = [j * DELR for _, j in LIFTS[0]]
        ax.axvspan(min(pit_x), max(pit_x) + DELR, color="0.92", zorder=0)
        ax.set_xlim(0, NCOL * DELR)
        ax.set_xlabel("Distance, in meters")
        ax.set_ylabel("Water-table elevation, in meters")
        ax.legend(fontsize=6, loc="lower left")
        fig.savefig(FIGPTH / "TACPitWaterTable.pdf")
        plt.close(fig)


def plot_time_series(res):
    with styles.USGSPlot():
        fig, axes = plt.subplots(
            3, 1, figsize=(6.8, 6.5), sharex=True, constrained_layout=True
        )
        for key, ls, label in (
            ("backfill", "-", "Backfill properties (TVK and TVS)"),
            ("original", ":", "Aquifer properties"),
        ):
            r = res[key]
            t = r["times"] / 365.0
            axes[0].plot(t, r["drn"], ls, color="k", lw=1.0, label=label)
            st = r["stage"]
            active = st["time"] > PERIODS[0][0] + 4 * 365.0
            axes[1].plot(
                st["time"][active] / 365.0, st["STAGE"][active], ls, color="k", lw=1.0
            )
            axes[2].plot(
                r["hobs"]["time"] / 365.0, r["hobs"]["HOBS"], ls, color="k", lw=1.0
            )
        axes[2].set_xlim(0, 15)
        axes[0].set_ylabel("Drain discharge,\nin cubic meters per day")
        axes[1].set_ylabel("Lake stage,\nin meters")
        axes[2].set_ylabel("Head at observation\ncell, in meters")
        axes[2].set_xlabel("Time, in years")
        axes[0].legend(fontsize=7)
        for ax, letter in zip(axes, "ABC"):
            styles.heading(ax, letter=letter)
        fig.align_labels()
        fig.savefig(FIGPTH / "TACPitTimeSeries.pdf")
        plt.close(fig)


def main():
    FIGPTH.mkdir(exist_ok=True)
    res = {}
    with tempfile.TemporaryDirectory() as tmp:
        for key, props in (("backfill", True), ("original", False)):
            ws = Path(tmp) / key
            build(ws, props)
            res[key] = results(ws)
        plot_geometry()
        plot_water_table(res)
        plot_time_series(res)
        t0 = PERIODS[0][0] + 4 * 365.0
        for key in ("backfill", "original"):
            r = res[key]
            st, ho = r["stage"], r["hobs"]
            print(f"{key}:")
            print(f"  removed by excavation (m3): {r['removed'].sum():.0f}")
            print(f"  added with backfill (m3): {r['added'].sum():.0f}")
            for i in range(1, 5):
                pk = r["drn"][
                    (r["times"] > (i - 1) * 365) & (r["times"] <= i * 365 + 1)
                ]
                print(f"  peak drain discharge, lift {i} (m3/d): {pk.max():.1f}")
            for y in (0.5, 1.0, 10.0):
                t = t0 + y * 365.0
                stage = np.interp(t, st["time"], st["STAGE"])
                head = np.interp(t, ho["time"], ho["HOBS"])
                print(
                    f"  {y} yr after backfill: stage {stage:.2f} m, head {head:.2f} m"
                )
            print(f"  end: stage {st['STAGE'][-1]:.2f} m, head {ho['HOBS'][-1]:.2f} m")


if __name__ == "__main__":
    main()
