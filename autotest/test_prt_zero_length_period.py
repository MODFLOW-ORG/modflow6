"""
PRT with a stress period of zero length, first, in the middle or last.
Flows are steady and read from files.

Tracks should match those from the same simulation without the
zero-length period, including releases and tracking times that
coincide with it. Budget rates should be zero in that period.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework

simname = "zperlen"
nlay, nrow, ncol = 1, 3, 10
top, botm = 1.0, [0.0]
PERLEN = 10.0
NPER = 2  # stress periods of nonzero length
TIMES = [0.0, PERLEN, 2 * PERLEN]  # release times
TRACKTIMES = [0.0, 5.0, PERLEN, 15.0, 2 * PERLEN]
# position of the zero-length period
KZERO = {"first": 0, "mid": 1, "last": 2}
GRIDS = ["dis", "disvt"]  # Pollock's method, ternary method
cases = [f"{simname}_{pos}_{grid}" for pos in KZERO for grid in GRIDS]
TIMESTEP = 2


def parse(name):
    _, pos, grid = name.split("_")
    return KZERO[pos], grid


def get_perioddata(kzero=None):
    perioddata = [(PERLEN, 1, 1.0)] * NPER
    if kzero is not None:
        perioddata.insert(kzero, (0.0, 1, 1.0))
    return perioddata


def add_dis(model, grid):
    kwargs = dict(nlay=nlay, nrow=nrow, ncol=ncol, delr=1.0, delc=1.0, botm=botm)
    prefix = "Gwf" if isinstance(model, flopy.mf6.ModflowGwf) else "Prt"
    if grid == "dis":
        getattr(flopy.mf6, f"Modflow{prefix}dis")(model, top=top, **kwargs)
    else:
        getattr(flopy.mf6, f"Modflow{prefix}disv")(
            model, **get_disv_kwargs(tp=top, **kwargs)
        )


def cellid(grid, i, j):
    return (0, i, j) if grid == "dis" else (0, i * ncol + j)


def build_gwf_sim(ws, mf6, grid, perioddata):
    sim = flopy.mf6.MFSimulation(sim_name="gwf", exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    add_dis(gwf, grid)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    chd = [[cellid(grid, i, 0), 2.0] for i in range(nrow)]
    chd += [[cellid(grid, i, ncol - 1), 1.0] for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(ws, gwf_ws, mf6, grid, perioddata):
    sim = flopy.mf6.MFSimulation(sim_name="prt", exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt")
    add_dis(prt, grid)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.5)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, cellid(grid, 1, 2), 2.4, 1.3, 0.5)],
        nreleasetimes=len(TIMES),
        releasetimes=[(t,) for t in TIMES],
        exit_solve_tolerance=1e-10,
        dev_forceternary=grid == "disvt",
    )
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / "gwf.hds"),
            ("GWFBUDGET", gwf_ws / "gwf.bud"),
        ],
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        trackcsv_filerecord="prt.trk.csv",
        budgetcsv_filerecord="prt.bud.csv",
        ntracktimes=len(TRACKTIMES),
        tracktimes=[(t,) for t in TRACKTIMES],
    )
    ems = flopy.mf6.ModflowEms(sim)
    sim.register_solution_package(ems, [prt.name])
    return sim


def build_models(idx, test):
    kzero, grid = parse(test.name)
    mf6 = test.targets["mf6"]
    sims = []
    for prefix, perioddata in [
        ("", get_perioddata(kzero)),
        ("ref-", get_perioddata()),
    ]:
        gwf_ws = test.workspace / f"{prefix}gwf"
        prt_ws = test.workspace / f"{prefix}prt"
        sims.append(build_gwf_sim(gwf_ws, mf6, grid, perioddata))
        sims.append(build_prt_sim(prt_ws, gwf_ws, mf6, grid, perioddata))
    return sims


def get_tracks(ws):
    # periods are numbered differently in the two simulations,
    # and one has an extra time step
    df = pd.read_csv(ws / "prt.trk.csv")
    df = df[df.ireason != TIMESTEP]
    return df.sort_values(["trelease", "t", "ireason", "x"], ignore_index=True)


def check_output(idx, test):
    kzero, _ = parse(test.name)
    actual = get_tracks(test.workspace / "prt")
    expected = get_tracks(test.workspace / "ref-prt")
    assert expected.trelease.unique().tolist() == TIMES
    assert len(actual) == len(expected)
    cols = ["ireason", "istatus", "icell", "trelease", "t", "x", "y", "z"]
    assert np.allclose(actual[cols], expected[cols], atol=1e-6)

    bud = pd.read_csv(test.workspace / "prt" / "prt.bud.csv")
    assert len(bud) == NPER + 1
    assert np.allclose(bud["PERCENT_DIFFERENCE"], 0.0)
    rates = bud.drop(columns=["time", "PERCENT_DIFFERENCE"])
    assert (rates.iloc[kzero] == 0.0).all()
    assert (rates.drop(index=kzero)["TOTAL_IN"] > 0.0).all()


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
    )
    test.run()
