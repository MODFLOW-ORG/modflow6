"""
Test that a GWF-PRT exchange is rejected in a parallel simulation.

There are two separate GWF models, each coupled to a PRT model. Each
GWF model and its PRT model are assigned to their own process.
"""

from pathlib import Path

import flopy
import pytest
from framework import TestFramework

cases = ["par_prtexg"]


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(sim, pname="ims", filename=f"{name}.ims")
    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{name}.ems")
    dis = {"nrow": 1, "ncol": 3, "top": 1.0, "botm": 0.0}
    gwf_names, prt_names = ["gwf0", "gwf1"], ["prt0", "prt1"]

    for gwf_name, prt_name in zip(gwf_names, prt_names):
        gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name)
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf)
        flopy.mf6.ModflowGwfnpf(gwf)
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]]
        )

        prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
        flopy.mf6.ModflowPrtdis(prt, **dis)
        flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
        flopy.mf6.ModflowPrtprp(
            prt,
            nreleasepts=1,
            packagedata=[(0, (0, 0, 0), 0.5, 0.5, 0.5)],
            perioddata={0: ["FIRST"]},
        )
        flopy.mf6.ModflowGwfprt(
            sim,
            exgtype="GWF6-PRT6",
            exgmnamea=gwf_name,
            exgmnameb=prt_name,
            filename=f"{gwf_name}.gwfprt",
        )

    sim.register_solution_package(ims, gwf_names)
    sim.register_solution_package(ems, prt_names)
    partitions = [
        (name, rank)
        for names in (gwf_names, prt_names)
        for rank, name in enumerate(names)
    ]
    flopy.mf6.ModflowUtlhpc(sim, partitions=partitions)
    return sim


def check_output(idx, test):
    # each process has a list file, and the first to stop has the
    # message, which may be wrapped over several lines
    lst = " ".join(p.read_text() for p in Path(test.workspace).glob("mfsim*.lst"))
    lst = " ".join(lst.split())
    assert "GWF6-PRT6 coupling is not supported" in lst


@pytest.mark.parallel
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        xfail=True,
        parallel=True,
        ncpus=2,
    )
    test.run()
