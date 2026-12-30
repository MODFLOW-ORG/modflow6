"""
A particle above the water table in a partially saturated cell with no
exit face follows DRY_TRACKING_METHOD, unless the cell contains a sink,
in which case it terminates with status 5.

The grid is a closed row of 3 cells. In stress period 1 there is no flow
between cells, so no cell has an exit face. In stress period 2 the water
table rises above the particle and water flows from left to right. The
particle is released in the middle cell at the start of the simulation.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

simname = "prtdrynef"
gwfname, prtname = "gwf", "prt"
KINDS = ["noflow", "sink"]
METHODS = ["drop", "stop", "stay"]
cases = [f"{simname}_{k}_{m}" for k in KINDS for m in METHODS]

nper, perlen = 2, 10.0
top, bot = 10.0, 0.0
sy = porosity = 0.1
wt1, wt2 = 5.0, 9.0  # water table in each period
qthru = 0.01  # flow along the row in period 2
qsink = -1.0e-4
xrpt, yrpt, zrpt = 1.5, 0.5, 7.0
cells = [(0, 0, j) for j in range(3)]

TIMESTEP, TERMINATE, DROPPED = 2, 3, 6
TERM_NO_EXITS, TERM_INACTIVE, TERM_TIMEOUT = 5, 7, 10


def add_tdis(sim):
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(perlen, 1, 1.0)] * nper)


def add_dis(cls, model):
    cls(model, nlay=1, nrow=1, ncol=3, delr=1.0, delc=1.0, top=top, botm=bot)


def build_gwf_sim(name, ws, mf6, kind):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    add_tdis(sim)
    flopy.mf6.ModflowIms(
        sim, outer_dvclose=1e-9, inner_dvclose=1e-10, linear_acceleration="BICGSTAB"
    )
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=gwfname, save_flows=True, newtonoptions="NEWTON"
    )
    add_dis(flopy.mf6.ModflowGwfdis, gwf)
    flopy.mf6.ModflowGwfic(gwf, strt=wt1)
    flopy.mf6.ModflowGwfnpf(
        gwf, icelltype=1, k=10.0, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=sy, transient={0: True})
    sinks = [[c, qsink] for c in cells] if kind == "sink" else []
    rise = [[c, (wt2 - wt1) * sy / perlen] for c in cells]
    through = [[cells[0], qthru], [cells[-1], -qthru]]
    flopy.mf6.ModflowGwfwel(
        gwf, maxbound=5, stress_period_data={0: sinks, 1: rise + through}
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6, method):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    add_tdis(sim)
    prt = flopy.mf6.ModflowPrt(sim, modelname=prtname)
    add_dis(flopy.mf6.ModflowPrtdis, prt)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=1,
        packagedata=[[0, cells[1], xrpt, yrpt, zrpt]],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        dry_tracking_method=method,
        exit_solve_tolerance=1e-8,
    )
    flopy.mf6.ModflowPrtoc(prt, pname="oc", trackcsv_filerecord=[f"{prtname}.trk.csv"])
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwfname}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{prtname}.ems")
    sim.register_solution_package(ems, [prt.name])
    return sim


def build_models(test, kind, method):
    mf6 = test.targets["mf6"]
    gwf_ws, prt_ws = test.workspace, test.workspace / "prt"
    return (
        build_gwf_sim(test.name, gwf_ws, mf6, kind),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6, method),
    )


def check_output(test, kind, method):
    hds = flopy.utils.HeadFile(test.workspace / f"{gwfname}.hds").get_alldata()
    trk = pd.read_csv(test.workspace / "prt" / f"{prtname}.trk.csv")

    # the particle is above the water table in period 1, below it in period 2
    assert (hds[0] < zrpt).all() and (hds[1] > zrpt).all(), hds

    end = trk.iloc[-1]
    assert end.ireason == TERMINATE, trk
    dropped = trk[trk.ireason == DROPPED]

    if kind == "sink":
        # captured where it was released
        assert end.istatus == TERM_NO_EXITS, trk
        assert end.t == 0.0 and np.isclose(end.z, zrpt), trk
        assert dropped.empty, trk
    elif method == "drop":
        # dropped to the water table, where there is no exit face
        assert len(dropped) == 1, trk
        assert end.istatus == TERM_NO_EXITS, trk
        assert end.t == 0.0 and np.isclose(end.z, wt1), trk
    elif method == "stop":
        assert end.istatus == TERM_INACTIVE, trk
        assert end.t == 0.0 and np.isclose(end.z, zrpt), trk
    else:
        # held through period 1, then carried right in period 2
        held = trk[(trk.kper == 1) & (trk.ireason == TIMESTEP)]
        assert len(held) == 1, trk
        assert np.allclose(held[["t", "x", "z"]], [perlen, xrpt, zrpt]), trk
        assert end.istatus == TERM_TIMEOUT, trk
        assert end.t == nper * perlen and end.x > xrpt, trk


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    kind, method = name.split("_")[1:]
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(t, kind, method),
        check=lambda t: check_output(t, kind, method),
        targets=targets,
        compare=None,
    )
    test.run()
