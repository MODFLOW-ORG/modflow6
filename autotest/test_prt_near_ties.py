"""
Near-ties between a particle's cell exit and another event time.

A cell exit time computed by PRT can differ in the last bit or two between
compilers and floating point models. If another event falls within that
roundoff of the exit, which is reported first should not depend on it:

    ttime:  tracking times 1, 10 and 40 ulps after (computed) cell exit
            times. Each is treated as equal to the exit time, so it's
            reported in the cell being left, just before the exit, as it
            would be for an exact tie, rather than in the next cell, just
            after the exit. Only the clock is moved: the tracking time and
            the exit are reported at the computed exit point, and the path
            is the same as without tracking times. (A 1-ulp snap moves the
            particle by less than an ulp of its position, so only the wider
            ones show it.)
    tstep:  the end of the first stress period (and time step) 1 ulp before
            the particle's first cell exit. The exit is treated as happening
            at the end of the time step, so no time step event is reported
            in the release cell, and the exit happens at the step end.

The exit times are found by a preliminary run without tracking times, and
the flow field is steady, so they are the same in the run being checked.
Each case runs on a DIS grid with Pollock's method, and on a DISV grid with
Pollock's method and with the ternary method.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "nties"
nrow = ncol = 10
top, botm = 1.0, [0.0]
porosity = 0.1
perlen = 1.0
RELEASE_CELL = (0, 2, 2)
# off the cell center and the grid's line of symmetry, so the particle
# doesn't track exactly along an internal edge between ternary subcells
RELEASE_POINT = (2.4, 7.3, 0.5)
GRIDS = {"dis": "pollock", "disv": "pollock", "disvt": "ternary"}
CASES = ["ttime", "tstep"]
cases = [f"{simname}{case[1]}_{grid}" for case in CASES for grid in GRIDS]

# how far after each exit the tracking times are, all within is_close
ULPS = (1, 10, 40)

RELEASE, EXIT, TIMESTEP, TERMINATE, USERTIME = 0, 1, 2, 3, 5


def parse(name):
    code, grid = name[len(simname) :].split("_")
    case = next(c for c in CASES if c[1] == code)
    return case, grid


def float_exactly(sim):
    # write floats with enough digits to round-trip, since times
    # must be a few ulps from computed exit times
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


def icell(grid, kij):
    """1-based cell number as written to track output."""
    _, i, j = kij
    return i * ncol + j + 1


def tdis(sim, perioddata):
    flopy.mf6.ModflowTdis(
        sim, time_units="DAYS", nper=len(perioddata), perioddata=perioddata
    )


def build_gwf_sim(name, ws, mf6, grid, perioddata):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    float_exactly(sim)
    tdis(sim, perioddata)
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


def build_prt_sim(name, gwf_ws, prt_ws, mf6, grid, perioddata, tracktimes):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    float_exactly(sim)
    tdis(sim, perioddata)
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
        # one release, at time 0 (period settings would fill forward)
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dev_forceternary=GRIDS[grid] == "ternary",
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        pname="oc",
        trackcsv_filerecord=[f"{prtname}.trk.csv"],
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


def read_track(ws, name):
    prtname = get_model_name(name, "prt")
    return pd.read_csv(Path(ws) / f"{prtname}.trk.csv")


def exit_times(name, ws, mf6, grid):
    """
    Run without tracking times. Return the first few cell exit times,
    and all the exit records.
    """
    perioddata = [(perlen, 1, 1.0)]
    gwf_ws = Path(ws) / "pre_gwf"
    gwf_sim = build_gwf_sim(name, gwf_ws, mf6, grid, perioddata)
    gwf_sim.write_simulation(silent=True)
    assert gwf_sim.run_simulation(silent=True)[0]
    prt_ws = Path(ws) / "pre_prt"
    sim = build_prt_sim(name, gwf_ws, prt_ws, mf6, grid, perioddata, None)
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    trk = read_track(prt_ws, name)
    exits = trk[trk.ireason == EXIT]
    times = exits[exits.t > 0].t.unique()
    assert len(times) >= 3
    return [float(t) for t in times[:3]], exits


def build_models(test, grid, case):
    mf6 = test.targets["mf6"]
    texits, exits = exit_times(test.name, test.workspace, mf6, grid)
    test.texits = texits
    test.exits = exits
    if case == "ttime":
        perioddata = [(perlen, 1, 1.0)]
        tracktimes = [float(t + k * np.spacing(t)) for t, k in zip(texits, ULPS)]
    else:
        tstep = float(np.nextafter(texits[0], -np.inf))
        perioddata = [(tstep, 1, 1.0), (perlen - tstep, 1, 1.0)]
        tracktimes = None
    test.tracktimes = tracktimes
    test.tstep = perioddata[0][0]
    gwf_sim = build_gwf_sim(test.name, test.workspace, mf6, grid, perioddata)
    prt_sim = build_prt_sim(
        test.name,
        test.workspace,
        test.workspace / "prt",
        mf6,
        grid,
        perioddata,
        tracktimes,
    )
    return gwf_sim, prt_sim


def check_output(test, grid, case):
    trk = read_track(test.workspace / "prt", test.name)
    trk = trk.reset_index(drop=True)
    assert trk.ireason.iloc[0] == RELEASE
    assert (np.diff(trk.t) >= 0).all(), "times decrease"

    if case == "ttime":
        for t in test.tracktimes:
            # the tracking time is reported once, in the cell being left,
            # immediately followed by the exit, at the tracking time
            at = trk.index[(trk.ireason == USERTIME) & (trk.t == t)]
            assert len(at) == 1, f"tracking time {t!r} reported {len(at)}x:\n{trk}"
            i = at[0]
            nxt = trk.iloc[i + 1]
            assert nxt.ireason == EXIT and nxt.t == t, (
                f"tracking time {t!r} not reported just before the exit "
                f"(in the cell being left):\n{trk.iloc[max(i - 2, 0) : i + 3]}"
            )
            assert nxt.icell == trk.iloc[i].icell
            # only the clock is snapped: the tracking time is reported
            # at the exit point, not past it
            xyz = ["x", "y", "z"]
            assert (trk.iloc[i][xyz] == nxt[xyz]).all(), trk.iloc[i : i + 2]
    else:
        tstep = test.tstep
        release = icell(grid, RELEASE_CELL)
        in_release = trk[trk.icell == release]
        assert not (in_release.ireason == TIMESTEP).any(), (
            f"time step event at {tstep!r} reported in the release cell, "
            f"before the exit 1 ulp later:\n{trk.head(6)}"
        )
        exits = in_release[in_release.ireason == EXIT]
        assert len(exits) == 1 and exits.t.iloc[0] == tstep, trk.head(6)

    # snapping the clock doesn't move the path: the particle exits the
    # same cells at the same points as in the run without near-ties. In
    # the tstep case only the exit at the step end compares, since the
    # flow solution in the second period differs.
    exits = trk[trk.ireason == EXIT].reset_index(drop=True)
    pre = test.exits.reset_index(drop=True)
    if case == "tstep":
        n = len(pre[pre.t <= test.texits[0]])
        exits, pre = exits.head(n), pre.head(n)
    cols = ["icell", "x", "y", "z"]
    assert len(exits) == len(pre), f"\n{exits}\n{pre}"
    moved = (exits[cols] != pre[cols]).any(axis=1)
    assert not moved.any(), (
        f"exit points moved:\n{exits[moved]}\nwithout near-ties:\n{pre[moved]}"
    )


@pytest.mark.parametrize("name", cases)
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
