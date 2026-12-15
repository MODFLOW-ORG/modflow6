"""
Test that PRT models are rejected in a parallel simulation when an
HPC file assigns models to processes.

There are two separate PRT models, each on its own process. They get
flows from GWF models in the same simulation, or from files. The files
do not exist, as the simulation stops before it opens them.
"""

from pathlib import Path

import flopy
import pytest
from framework import TestFramework

cases = ["par_prt_exg", "par_prt_fmi"]


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim)
    dis = {"nrow": 1, "ncol": 3, "top": 1.0, "botm": 0.0}
    gwf_names, prt_names = ["gwf0", "gwf1"], ["prt0", "prt1"]
    with_gwf = "exg" in name

    if with_gwf:
        ims = flopy.mf6.ModflowIms(sim, pname="ims", filename=f"{name}.ims")
        for gwf_name in gwf_names:
            gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name)
            flopy.mf6.ModflowGwfdis(gwf, **dis)
            flopy.mf6.ModflowGwfic(gwf)
            flopy.mf6.ModflowGwfnpf(gwf)
            flopy.mf6.ModflowGwfchd(
                gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]]
            )
        sim.register_solution_package(ims, gwf_names)

    ems = flopy.mf6.ModflowEms(sim, pname="ems", filename=f"{name}.ems")
    for gwf_name, prt_name in zip(gwf_names, prt_names):
        prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
        flopy.mf6.ModflowPrtdis(prt, **dis)
        flopy.mf6.ModflowPrtmip(prt, porosity=0.1)
        flopy.mf6.ModflowPrtprp(
            prt,
            nreleasepts=1,
            packagedata=[(0, (0, 0, 0), 0.5, 0.5, 0.5)],
            perioddata={0: ["FIRST"]},
        )
        if with_gwf:
            flopy.mf6.ModflowGwfprt(
                sim,
                exgtype="GWF6-PRT6",
                exgmnamea=gwf_name,
                exgmnameb=prt_name,
                filename=f"{gwf_name}.gwfprt",
            )
        else:
            flopy.mf6.ModflowPrtfmi(
                prt,
                packagedata=[
                    ("GWFHEAD", f"{gwf_name}.hds"),
                    ("GWFBUDGET", f"{gwf_name}.bud"),
                ],
            )
    sim.register_solution_package(ems, prt_names)

    partitions = [(n, rank) for rank, n in enumerate(prt_names)]
    if with_gwf:
        partitions += [(n, rank) for rank, n in enumerate(gwf_names)]
    flopy.mf6.ModflowUtlhpc(sim, partitions=partitions)
    return sim


def check_output(idx, test):
    # each process has a list file, and the first to stop has the
    # message, which may be wrapped over several lines
    lst = " ".join(p.read_text() for p in Path(test.workspace).glob("mfsim*.lst"))
    lst = " ".join(lst.split())
    assert "Model type PRT6 not supported in parallel mode" in lst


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
