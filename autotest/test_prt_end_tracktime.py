"""
Tracking times and releases at the end of a time step or of tracking.

Floating point sums can end a time step, the simulation or a particle's
STOPTRAVELTIME just short of the expected time. Events at the expected
time should still occur, in the time step that is ending.
EXTEND_TRACKING is off.

    end:      a tracking time at the end of the simulation is reported;
              one after it is not, with a warning
    stoptt:   a tracking time at STOPTRAVELTIME is reported, and the
              particle terminates there
    cap:      STOPTIME bounds the stop time, so a tracking time just
              after it is not reported
    release:  a release at the end of the simulation happens, and all
              particles end there; one after it is skipped, with a
              warning
    boundary: a release time and a tracking time at the end of a time
              step belong to that step, and the release replaces one
              that a period block sets for the start of the next step
    period:   a particle released by a period block at the start of a
              time step reports a tracking time there
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "endtt"
nrow = ncol = 10
top, botm = 1.0, [0.0]
porosity = 0.1
nper, perlen = 10, 0.1
PERIODDATA = [(perlen, 1, 1.0)] * nper
TEND = 1.0  # the end of the simulation, as a user would type it
TRELEASE, STOPTRAVELTIME, TSTOP = 0.35, 0.1, 0.45
TLATE = np.nextafter(TSTOP, np.inf)
KPER8, TSTEP8, TSTEP9 = 8, 0.8, 0.9  # ends of periods 8 and 9, as typed
CASES = {
    # case: (release times, tracking times, stop travel time, stop time)
    "end": ([0.0], [0.5, TEND, 1.5], None, None),
    "stoptt": ([TRELEASE], [0.4, TSTOP, 0.5], STOPTRAVELTIME, None),
    "cap": ([TRELEASE], [0.4, TLATE], STOPTRAVELTIME, TSTOP),
    "release": ([0.0, TEND, 1.5], None, None, None),
    "boundary": ([0.0, TSTEP8], [TSTEP8, TSTEP9], None, None),
    "period": (None, [TSTEP8, TSTEP9], None, None),
}
# cases with a release at the start of period 9 only (zero-based here)
PERIOD_CASES = ["boundary", "period"]
RELEASE_PERIOD = {KPER8: ["FIRST"], KPER8 + 1: []}
RELEASE_CELL = (0, 2, 2)
# off the cell center and the grid's line of symmetry, so the particle
# doesn't track exactly along an internal edge between ternary subcells
RELEASE_POINT = (2.4, 7.3, 0.5)
GRIDS = {"dis": "pollock", "disv": "pollock", "disvt": "ternary"}
cases = [f"{simname}{case[0]}_{grid}" for case in CASES for grid in GRIDS]

RELEASE, EXIT, TIMESTEP, TERMINATE, USERTIME = 0, 1, 2, 3, 5


def parse(name):
    code, grid = name[len(simname) :].split("_")
    case = next(c for c in CASES if c[0] == code)
    return case, grid


def float_exactly(sim):
    sim.simulation_data.float_precision = 17
    sim.simulation_data.float_characters = 26


def add_dis(model, grid):
    gwf = isinstance(model, flopy.mf6.ModflowGwf)
    if grid == "dis":
        cls = flopy.mf6.ModflowGwfdis if gwf else flopy.mf6.ModflowPrtdis
        cls(
            model,
            nlay=1,
            nrow=nrow,
            ncol=ncol,
            delr=1.0,
            delc=1.0,
            top=top,
            botm=botm,
        )
    else:
        cls = flopy.mf6.ModflowGwfdisv if gwf else flopy.mf6.ModflowPrtdisv
        cls(
            model,
            **get_disv_kwargs(
                nlay=1,
                nrow=nrow,
                ncol=ncol,
                delr=1.0,
                delc=1.0,
                tp=top,
                botm=botm,
            ),
        )


def cellid(grid, kij):
    k, i, j = kij
    return (k, i, j) if grid == "dis" else (k, i * ncol + j)


def build_gwf_sim(name, ws, mf6, grid):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    float_exactly(sim)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=nper, perioddata=PERIODDATA)
    gwfname = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname, save_flows=True)
    add_dis(gwf, grid)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [cellid(grid, (0, 0, 0)), top],
            [cellid(grid, (0, nrow - 1, ncol - 1)), 0.0],
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(sim)
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6, grid, case):
    releasetimes, tracktimes, stoptraveltime, stoptime = CASES[case]
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    float_exactly(sim)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=nper, perioddata=PERIODDATA)
    prtname = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prtname)
    add_dis(prt, grid)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    x, y, z = RELEASE_POINT
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=1,
        packagedata=[[0, cellid(grid, RELEASE_CELL), x, y, z]],
        nreleasetimes=len(releasetimes) if releasetimes else None,
        releasetimes=[(t,) for t in releasetimes] if releasetimes else None,
        perioddata=RELEASE_PERIOD if case in PERIOD_CASES else None,
        stoptraveltime=stoptraveltime,
        stoptime=stoptime,
        dev_forceternary=GRIDS[grid] == "ternary",
        extend_tracking=False,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        pname="oc",
        trackcsv_filerecord=[f"{prtname}.trk.csv"],
        budgetcsv_filerecord=[f"{prtname}.bud.csv"],
        ntracktimes=len(tracktimes) if tracktimes else None,
        tracktimes=[(t,) for t in tracktimes] if tracktimes else None,
    )
    gwfname = get_model_name(name, "gwf")
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", Path(gwf_ws) / f"{gwfname}.hds"),
            ("GWFBUDGET", Path(gwf_ws) / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{prtname}.ems")
    sim.register_solution_package(ems, [prt.name])
    return sim


def build_models(test, grid, case):
    mf6 = test.targets["mf6"]
    gwf_sim = build_gwf_sim(test.name, test.workspace, mf6, grid)
    prt_sim = build_prt_sim(
        test.name, test.workspace, test.workspace / "prt", mf6, grid, case
    )
    return gwf_sim, prt_sim


def read_lst(test):
    lst = (test.workspace / "prt" / "mfsim.lst").read_text().upper()
    return " ".join(lst.split())  # messages are wrapped


def check_end(trk, test):
    # the tracking time at the typed end is reported once, in the last step
    at = trk[(trk.ireason == USERTIME) & (trk.t == TEND)]
    assert len(at) == 1, f"tracking time {TEND} reported {len(at)} times:\n{trk}"
    assert at.kper.iloc[0] == nper

    # the particle was still moving: the final time step and termination
    # events are reported at the tracking time, not before it
    last = trk.tail(2)
    assert list(last.ireason) == [TIMESTEP, TERMINATE], trk.tail(4)
    assert (last.t == TEND).all(), trk.tail(4)

    # the tracking time well after the end isn't reported, with a warning
    assert (trk.t <= TEND).all(), trk.tail(4)
    assert "1 TRACKING TIME(S) AFTER THE END OF THE SIMULATION" in read_lst(test)


def check_stoptt(trk, test):
    # the premise: the computed stop time is just below the typed one
    tstop = TRELEASE + STOPTRAVELTIME
    assert tstop < TSTOP and np.nextafter(tstop, np.inf) == TSTOP

    # the tracking time at the typed stop time is reported once, and the
    # termination follows at the same time; the later one isn't reported
    at = trk[(trk.ireason == USERTIME) & (trk.t == TSTOP)]
    assert len(at) == 1, f"tracking time {TSTOP} reported {len(at)} times:\n{trk}"
    last = trk.iloc[-1]
    assert last.ireason == TERMINATE and last.t == TSTOP, trk.tail(4)
    assert (trk.t <= TSTOP).all(), trk.tail(4)


def check_cap(trk, test):
    # the stop time moves onto STOPTIME, not past it to the tracking time
    assert not ((trk.ireason == USERTIME) & (trk.t == TLATE)).any(), trk.tail(4)
    last = trk.iloc[-1]
    assert last.ireason == TERMINATE and last.t == TSTOP, trk.tail(4)


def check_release(trk, test):
    # the release at the typed end isn't skipped: the particle is
    # released and terminated there, in the last time step, with a time
    # step event in between, as for a release exactly at the end
    late = trk[trk.trelease == TEND]
    assert list(late.ireason) == [RELEASE, TIMESTEP, TERMINATE], f"\n{late}"
    assert (late.t == TEND).all() and (late.kper == nper).all(), late

    # the first particle also ends at the release time
    first = trk[trk.trelease == 0.0]
    assert first.ireason.iloc[-1] == TERMINATE
    assert first.t.iloc[-1] == TEND, first.tail(2)

    # the release well after the end is skipped, with a warning
    assert not (trk.trelease == 1.5).any()
    lst = read_lst(test)
    # only the release at 1.5 is skipped
    assert lst.count("SKIPPING RELEASE TIME") == 1 and "(T=1.5" in lst


def check_boundary(trk, test):
    # there is one release at the typed end of period 8, in period 8
    release = trk[(trk.ireason == RELEASE) & (trk.trelease > 0)]
    assert list(release.t) == [TSTEP8], release
    assert list(release.kper) == [KPER8], release

    # its mass enters the budget of period 8 too
    prtname = get_model_name(test.name, "prt")
    bud = pd.read_csv(test.workspace / "prt" / f"{prtname}.bud.csv")
    released = bud[[c for c in bud.columns if c.startswith("PRP") and "_IN" in c]]
    assert list(np.flatnonzero(released.sum(axis=1)) + 1) == [1, KPER8], bud

    # both particles report both tracking times once, in the step that ends
    for _, p in trk.groupby("trelease"):
        at = p[p.ireason == USERTIME]
        assert list(at.t) == [TSTEP8, TSTEP9], at
        assert list(at.kper) == [KPER8, KPER8 + 1], at

    # the steps end at the tracking times
    ends = trk[(trk.trelease == 0.0) & (trk.ireason == TIMESTEP)]
    assert set(ends.t[ends.kper == KPER8]) == {TSTEP8}, ends
    assert set(ends.t[ends.kper == KPER8 + 1]) == {TSTEP9}, ends


def check_period(trk, test):
    release = trk[trk.ireason == RELEASE]
    assert list(release.kper) == [KPER8 + 1], release
    assert TSTEP8 - 1e-12 < release.t.iloc[0] < TSTEP8
    at = trk[trk.ireason == USERTIME]
    assert list(at.t) == [TSTEP8, TSTEP9], at
    assert (at.kper == KPER8 + 1).all(), at


def check_output(test, grid, case):
    # the premise: TDIS's computed ends are just below the typed ends
    ends = np.add.accumulate([perlen] * nper)
    for kper, t in [(KPER8, TSTEP8), (KPER8 + 1, TSTEP9), (nper, TEND)]:
        assert ends[kper - 1] < t and np.nextafter(ends[kper - 1], np.inf) == t

    prtname = get_model_name(test.name, "prt")
    trk = pd.read_csv(test.workspace / "prt" / f"{prtname}.trk.csv")
    assert trk.ireason.iloc[0] == RELEASE
    for _, p in trk.groupby("trelease"):
        assert (np.diff(p.t) >= 0).all(), f"times decrease:\n{p.tail(6)}"
    checks = {
        "end": check_end,
        "stoptt": check_stoptt,
        "cap": check_cap,
        "release": check_release,
        "boundary": check_boundary,
        "period": check_period,
    }
    checks[case](trk, test)


@pytest.mark.parametrize(
    "name",
    [
        pytest.param(c, marks=pytest.mark.developmode) if c.endswith("_disvt") else c
        for c in cases
    ],
)
def test_mf6model(name, function_tmpdir, targets):
    case, grid = parse(name)
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(t, grid, case),
        check=lambda t: check_output(t, grid, case),
        targets=targets,
        compare=None,
    )
    test.run()
