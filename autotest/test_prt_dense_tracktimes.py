"""
Tracking times closer together than the snap tolerance, at a late time.

At t = 1e15 s the tolerance for treating an exit and a tracking time as
coincident (2.2e-14 relative) is about 22 s, and a cell here takes about
1 s to cross. Tracking times only observe the particle, so it should exit
the same cells at the same points and times, and stop in the same place,
as it does with no tracking times.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from prt_test_utils import get_track_dtype

ncol = 30
tend = 1.0e15
trelease = tend - 60.0
# tracking time spacings (s): below the tolerance, and above it
SPACINGS = [0.5, 20.0, 30.0]
GRIDS = {"dis": "pollock", "disv": "ternary"}
EXIT, USERTIME = 1, 5


def add_dis(model, grid):
    gwf = isinstance(model, flopy.mf6.ModflowGwf)
    if grid == "dis":
        cls = flopy.mf6.ModflowGwfdis if gwf else flopy.mf6.ModflowPrtdis
        cls(model, nrow=1, ncol=ncol, top=1.0, botm=0.0)
    else:
        cls = flopy.mf6.ModflowGwfdisv if gwf else flopy.mf6.ModflowPrtdisv
        cls(
            model,
            **get_disv_kwargs(
                nlay=1, nrow=1, ncol=ncol, delr=1.0, delc=1.0, tp=1.0, botm=[0.0]
            ),
        )


def cellid(grid, j):
    return (0, 0, j) if grid == "dis" else (0, j)


def tdis(sim):
    flopy.mf6.ModflowTdis(sim, time_units="seconds", perioddata=[(tend, 1, 1.0)])


def run_gwf(ws, mf6, grid):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", exe_name=mf6, sim_ws=ws)
    tdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_dis(gwf, grid)
    # about 1 m/s with porosity 0.1
    flopy.mf6.ModflowGwfnpf(
        gwf, k=1.0, save_flows=True, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [cellid(grid, 0), 10.0],
            [cellid(grid, ncol - 1), 10.0 - 0.1 * (ncol - 1)],
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord="gwf.cbc",
        head_filerecord="gwf.hds",
        saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")],
    )
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]


def run_prt(ws, gwf_ws, mf6, grid, tracktimes):
    sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=ws)
    sim.simulation_data.float_precision = 17
    sim.simulation_data.float_characters = 26
    tdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    add_dis(prt, grid)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    # off the row's centerline, so a ternary particle isn't on a subcell edge
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, cellid(grid, 1), 1.3, 0.37, 0.5)],
        releasetimes=[(trelease,)],
        nreleasetimes=1,
        dev_forceternary=GRIDS[grid] == "ternary",
    )
    oc = {"track_filerecord": "prt.trk"}
    if tracktimes is not None:
        oc.update(ntracktimes=len(tracktimes), tracktimes=[(t,) for t in tracktimes])
    flopy.mf6.ModflowPrtoc(prt, **oc)
    gwf_ws = Path(gwf_ws).resolve()
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", str(gwf_ws / "gwf.hds")),
            ("GWFBUDGET", str(gwf_ws / "gwf.cbc")),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, [prt.name])
    sim.write_simulation(silent=True)
    assert sim.run_simulation(silent=True)[0]
    trk = Path(ws) / "prt.trk"
    dtype = get_track_dtype(trk.with_suffix(".trk.hdr"))
    return pd.DataFrame(np.fromfile(trk, dtype=dtype))


@pytest.mark.parametrize("spacing", SPACINGS)
@pytest.mark.parametrize("grid", list(GRIDS))
def test_dense_tracktimes(grid, spacing, function_tmpdir, targets):
    mf6 = targets["mf6"]
    gwf_ws = function_tmpdir / "gwf"
    run_gwf(gwf_ws, mf6, grid)
    pre = run_prt(function_tmpdir / "pre", gwf_ws, mf6, grid, None)
    tracktimes = trelease + spacing * np.arange(1, int(60 / spacing) + 1)
    trk = run_prt(function_tmpdir / "prt", gwf_ws, mf6, grid, tracktimes)

    assert (np.diff(trk.t) >= 0).all(), "times decrease"
    # each tracking time before the particle stops is reported once
    reported = trk[trk.ireason == USERTIME].t.tolist()
    assert reported == [t for t in tracktimes if t <= pre.t.iloc[-1]]

    cols = ["icell", "x", "y", "t"]
    exits = trk[trk.ireason == EXIT][cols].reset_index(drop=True)
    pre_exits = pre[pre.ireason == EXIT][cols].reset_index(drop=True)
    assert len(pre_exits) > 20
    assert len(exits) == len(pre_exits), (
        f"{len(exits)} exits with tracking times, {len(pre_exits)} without"
    )
    assert (exits == pre_exits).all().all(), f"\n{exits}\n{pre_exits}"
    last, pre_last = trk.iloc[-1], pre.iloc[-1]
    assert (last[cols + ["istatus"]] == pre_last[cols + ["istatus"]]).all()
