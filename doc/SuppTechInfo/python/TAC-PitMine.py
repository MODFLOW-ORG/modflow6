"""Generate the figures of the pit-mining example in the Transient Active Cell
(TAC) Package chapter of the MODFLOW 6 Supplemental Technical Information
document.

A cross section through an unconfined aquifer is excavated in four one-year
benches, the last only in the west part of the pit, with drains on the walls and
floor of the pit acting as seepage faces. Backfill is then placed as a ridge
that divides the pit, the drains are removed, and a lake is made active on each
side of the ridge. A SILL outlet connects the two lakes over the ridge crest,
and the lakes fill for 30 years. The backfill is given a higher hydraulic
conductivity, specific yield, and specific storage than the aquifer with the
TVK and TVS Utilities; a second simulation keeps the aquifer properties in the
backfill for comparison.

Figures written to ../Figures:
  TACPitGeometry.pdf   - the cross section, benches, backfill ridge, and lakes
  TACPitWaterTable.pdf - water table at the end of each bench and of recovery
  TACPitTimeSeries.pdf - drain discharge, lake stages, and head near the pit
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

# the pit: each bench removes two layers; benches 1 to 3 are each one column narrower
# on each side than the bench above, and bench 4 is only in the west part of the pit
BENCHES = [
    [(2 * i + kk, j) for kk in (0, 1) for j in range(20 + i, 41 - i)] for i in range(3)
] + [[(k, j) for k in (6, 7) for j in range(23, 30)]]
BENCH_COLORS = ["#f0f0f0", "#d9d9d9", "#bdbdbd", "#969696"]
EXCAVATED = [cell for bench in BENCHES for cell in bench]

# the backfill ridge between the lakes
CREST = 25.0  # elevation of the ridge crest and the sill (m)
BACKFILL = [(k, j) for k, j in EXCAVATED if 28 <= j <= 35 and BOTM[k] < CREST]
OPEN_PIT = [cell for cell in EXCAVATED if cell not in BACKFILL]
EAST_LAKE_COLUMN = 32  # first column of the east lake

# stress periods: steady state, four benches of one year, then backfill and
# 30 years of recovery
PERIODS = [(1.0, 1, 1.0)] + [(365.0, 24, 1.1)] * 4 + [(10950.0, 240, 1.02)]
NPER = len(PERIODS)
IBACKFILL = 5
TBACKFILL = sum(p[0] for p in PERIODS[:IBACKFILL])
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
    floor = {}
    for k, j in OPEN_PIT:
        floor[j] = max(floor.get(j, -1), k)
    conn = [[], []]  # west and east lakes
    for j, k in sorted(floor.items()):
        conn[j >= EAST_LAKE_COLUMN].append(
            [(k + 1, 0, j), "VERTICAL", 1.0, 0.0, 0.0, 0.0, 0.0]
        )
    for k, j in OPEN_PIT:
        top = TOP if k == 0 else BOTM[k - 1]
        for jj in (j - 1, j + 1):
            if (k, jj) not in OPEN_PIT:
                conn[j >= EAST_LAKE_COLUMN].append(
                    [(k, 0, jj), "HORIZONTAL", 1.0, BOTM[k], top, DELR / 2, DELC]
                )
    bottom = [
        min(BOTM[k] for j, k in floor.items() if (j >= EAST_LAKE_COLUMN) == east)
        for east in (False, True)
    ]
    return conn, bottom


def build(ws, backfill_properties):
    name = "pit"
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name=str(MF6_EXE))
    flopy.mf6.ModflowTdis(sim, nper=NPER, perioddata=PERIODS, time_units="days")
    flopy.mf6.ModflowIms(
        sim,
        outer_maximum=500,
        outer_dvclose=1e-5,
        inner_maximum=300,
        inner_dvclose=1e-7,
        rcloserecord=[1e-3, "strict"],
        linear_acceleration="BICGSTAB",
        under_relaxation="DBD",
        under_relaxation_theta=0.8,
        under_relaxation_kappa=0.1,
        under_relaxation_gamma=0.0,
        under_relaxation_momentum=0.0,
        backtracking_number=0,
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
    for i, bench in enumerate(BENCHES):
        excavated += bench
        drn[i + 1] = seepage_faces(set(excavated))
    drn[IBACKFILL] = []
    flopy.mf6.ModflowGwfdrn(gwf, stress_period_data=drn, save_flows=True)

    conn, bottom = lake_connections()
    active = []
    for n in (0, 1):
        active += [[n, "STATUS", "ACTIVE"], [n, "RAINFALL", RECH]]
    lak = flopy.mf6.ModflowGwflak(
        gwf,
        implicit=True,
        time_conversion=86400.0,
        save_flows=True,
        nlakes=2,
        noutlets=1,
        packagedata=[[n, bottom[n], len(conn[n])] for n in (0, 1)],
        connectiondata=[[n, i, *c] for n in (0, 1) for i, c in enumerate(conn[n])],
        outlets=[[0, 0, 1, "SILL", CREST, DELC, 0.0, 0.0]],
        perioddata={
            0: [[n, "STATUS", "INACTIVE"] for n in (0, 1)],
            IBACKFILL: active,
        },
    )
    lak.obs.initialize(
        continuous={
            "pit.lak.obs.csv": [("west", "stage", 1), ("east", "stage", 2)],
        }
    )

    tac = {
        i + 1: [[(k, 0, j), "INACTIVE"] for k, j in bench]
        for i, bench in enumerate(BENCHES)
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


def draw_benches(ax, dz=5.0):
    """Shade the cells of each bench, with a label dz above its floor."""
    for i, (bench, color) in enumerate(zip(BENCHES, BENCH_COLORS)):
        draw_cells(ax, bench, color)
        xm = np.mean([j for _, j in bench]) * DELR + DELR / 2
        ax.text(
            xm,
            BOTM[2 * i + 1] + dz,
            f"Bench {i + 1}",
            ha="center",
            va="center",
            fontsize=7,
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
        draw_benches(ax)
        draw_grid(ax)
        styles.heading(ax, letter="A", heading="Excavation in four benches")
        ax = axes[1]
        draw_cells(ax, BACKFILL, "#c7a26a")
        draw_cells(ax, OPEN_PIT, "#9ecae1")
        ax.plot([32 * DELR] * 2, [CREST, TOP], "k--", lw=1.0, zorder=5)
        for x, z, label in (
            (32.0, 20.0, "Backfill"),
            (27.0, 36.0, "West lake"),
            (35.5, 36.0, "East lake"),
        ):
            ax.text(x * DELR, z, label, ha="center", va="center", fontsize=7)
        draw_grid(ax)
        ax.set_xlabel("Distance, in meters")
        styles.heading(ax, letter="B", heading="After backfill")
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
            "End of bench 1",
            "End of bench 2",
            "End of bench 3",
            "End of bench 4",
            "30 years after backfill",
        ]
        lines = ["k-", "C1-", "C2-", "C3-", "C4-", "C9--"]
        for end, label, line in zip(ends, labels, lines):
            ax.plot(
                xc, water_table(hds.get_data(kstpkper=end)), line, label=label, lw=1.0
            )
        draw_benches(ax, dz=2.5)
        ax.set_xlim(0, NCOL * DELR)
        ax.set_ylim(0, TOP)
        ax.set_xlabel("Distance, in meters")
        ax.set_ylabel("Water-table elevation, in meters")
        styles.graph_legend(ax, loc="lower left", fontsize=6)
        fig.savefig(FIGPTH / "TACPitWaterTable.pdf")
        plt.close(fig)


def plot_time_series(res):
    with styles.USGSPlot():
        fig, axd = plt.subplot_mosaic(
            [["A"], ["B"], ["C"]], figsize=(6.8, 6.8), layout="constrained"
        )
        r = res["backfill"]
        t = (r["times"] - PERIODS[0][0]) / 365.0
        axd["A"].plot(t[t > 0], r["drn"][t > 0], color="k", lw=1.0)
        axd["A"].set_xlim(0, IBACKFILL - 1)
        axd["A"].set_ylim(bottom=0)
        axd["A"].set_xlabel("Time after the start of excavation, in years")
        axd["A"].set_ylabel("Drain discharge,\nin cubic meters per day")

        for key, ls, props in (
            ("backfill", "-", "backfill properties"),
            ("original", ":", "aquifer properties"),
        ):
            r = res[key]
            t = (r["stage"]["time"] - TBACKFILL) / 365.0
            fill = t > 0
            for lake, color in (("West", "#1f78b4"), ("East", "#d95f02")):
                stage = r["stage"][lake.upper()]
                label = f"{lake} lake, {props}"
                axd["B"].plot(
                    t[fill], stage[fill], ls, color=color, lw=1.0, label=label
                )
            axd["C"].plot(
                t[fill],
                r["hobs"]["HOBS"][fill],
                ls,
                color="k",
                lw=1.0,
                label=props.capitalize(),
            )
        axd["B"].axhline(CREST, color="0.5", lw=0.75, ls="--", label="Ridge crest")
        axd["B"].set_ylabel("Lake stage, in meters")
        axd["C"].set_ylabel("Head at observation\ncell, in meters")
        axd["C"].set_xlabel("Time after backfill, in years")
        for ax in (axd["B"], axd["C"]):
            ax.set_xscale("log")
            ax.set_xlim(0.01, PERIODS[IBACKFILL][0] / 365.0)
            ax.xaxis.set_major_formatter("{x:g}")
            styles.graph_legend(ax, loc="upper left", fontsize=6)
        for letter, ax in axd.items():
            styles.heading(ax, letter=letter)
        fig.align_labels()
        fig.savefig(FIGPTH / "TACPitTimeSeries.pdf")
        plt.close(fig)


def summarize(key, r):
    """Print the numbers quoted in the chapter."""
    st, ho = r["stage"], r["hobs"]
    print(f"{key}:")
    print(f"  removed by excavation (m3): {r['removed'].sum():.0f}")
    print(f"  added with backfill (m3): {r['added'].sum():.0f}")
    for i in range(1, 5):
        pk = r["drn"][(r["times"] > (i - 1) * 365 + 1) & (r["times"] <= i * 365 + 1)]
        print(f"  drain discharge, bench {i} (m3/d): {pk.max():.0f} to {pk[-1]:.0f}")
    t = (st["time"] - TBACKFILL) / 365.0
    west, east = st["WEST"], st["EAST"]
    fill = t > 0
    spill = fill & ((west > CREST) | (east > CREST))
    joined = fill & (west > CREST) & (east > CREST)
    first = "west" if west[spill][0] > CREST else "east"
    print(f"  {first} lake spills after {t[spill][0] * 365:.0f} days")
    print(f"  lakes coalesce after {t[joined][0] * 365:.0f} days")
    print(f"  stage difference once joined: {abs(west - east)[joined].max():.1e} m")
    for y in (0.5, 1.0, 10.0, 30.0):
        w, e, h = (np.interp(y, t, v) for v in (west, east, ho["HOBS"]))
        print(f"  {y} yr: west {w:.2f} m, east {e:.2f} m, head {h:.2f} m")
    wt = water_table(r["hds"].get_data(kstpkper=(0, 0)))
    pit_columns = sorted({j for _, j in EXCAVATED})
    print(
        f"  water table over the pit before excavation: "
        f"{wt[pit_columns].min():.2f} to {wt[pit_columns].max():.2f} m"
    )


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
        for key, r in res.items():
            summarize(key, r)
        b, o = res["backfill"], res["original"]
        late = b["stage"]["time"] >= TBACKFILL + 3650.0
        dstage = max(
            abs(b["stage"][n] - o["stage"][n])[late].max() for n in ("WEST", "EAST")
        )
        dhead = max(
            abs(b["hds"].get_data(totim=t) - o["hds"].get_data(totim=t)).max()
            for t in b["times"][late]
        )
        print(f"largest difference after 10 years: stage {dstage:.4f} m, ", end="")
        print(f"head {dhead:.4f} m")


if __name__ == "__main__":
    main()
