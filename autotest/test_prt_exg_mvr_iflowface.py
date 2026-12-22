"""
Test that PRT respects IFLOWFACE when flows come from a GWF model in
the same simulation and a package listed before the IFLOWFACE package
sends water to the mover.

A 1D grid has a drain in the first cell that sends its outflow to a
stream through the mover, and a constant head package, listed after the
drain, that assigns the flow out of the last cell to its east face. A
particle released near the left side of the grid should terminate on
that face.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

cases = ["prtexgmvr"]
ncol = 10


def build_models(idx, test):
    name = test.name
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    sim = flopy.mf6.MFSimulation(
        sim_name=name, sim_ws=test.workspace, exe_name=test.targets["mf6"]
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 1, 1.0)])

    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name)
    ims = flopy.mf6.ModflowIms(
        sim, filename=f"{gwf_name}.ims", outer_dvclose=1e-9, inner_dvclose=1e-10
    )
    sim.register_solution_package(ims, [gwf_name])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfdrn(
        gwf, pname="drn-1", mover=True, stress_period_data=[[(0, 0, 0), 9.9, 0.01]]
    )
    flopy.mf6.ModflowGwfchd(
        gwf,
        pname="chd-1",
        auxiliary=["IFLOWFACE"],
        stress_period_data=[[(0, 0, 0), 10.0, 1], [(0, 0, ncol - 1), 9.0, 3]],
    )
    flopy.mf6.ModflowGwfsfr(
        gwf,
        pname="sfr-1",
        mover=True,
        nreaches=1,
        packagedata=[(0, "NONE", 1.0, 1.0, 0.01, 1.0, 1.0, 0.0, 0.03, 0, 1.0, 0)],
        connectiondata=[(0,)],
    )
    flopy.mf6.ModflowGwfmvr(
        gwf,
        maxmvr=1,
        maxpackages=2,
        packages=[("drn-1",), ("sfr-1",)],
        perioddata=[("drn-1", 0, "sfr-1", 0, "FACTOR", 1.0)],
    )

    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(prt, nlay=1, nrow=1, ncol=ncol, top=1.0, botm=0.0)
    flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[(0, (0, 0, 1), 1.5, 0.5, 0.5)],
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-5,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])

    flopy.mf6.ModflowGwfprt(
        sim, exgtype="GWF6-PRT6", exgmnamea=gwf_name, exgmnameb=prt_name
    )
    return sim


def check_output(idx, test):
    prt_name = get_model_name(test.name, "prt")
    trk = pd.read_csv(test.workspace / f"{prt_name}.trk.csv")
    last = trk.iloc[-1]
    assert np.isclose(last.x, ncol)
    assert last.istatus == 2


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
