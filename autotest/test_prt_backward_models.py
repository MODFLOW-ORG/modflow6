"""
Test which simulations can track backward.

The BACKWARD option reverses the simulation's time discretization, so
all models must be PRT models, and adaptive time steps aren't allowed.
Flow is uniform and steady from left to right along one row.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "bkm"

ncol, delr = 11, 10.0
length = delr * (ncol - 1)
porosity = 0.1
velocity = 0.1
perlen = 100.0
x0 = 55.0

type_error = "simulation with backward tracking can contain only PRT models"
ats_error = "BACKWARD cannot be used with adaptive time steps"

# name: (number of PRT models, GWF model in the backward simulation,
#        GWF-PRT exchange, adaptive time steps, expected error)
cases = {
    "two": (2, False, False, False, None),
    "gwf": (1, True, False, False, type_error),
    "exg": (1, True, True, False, type_error),
    "noprt": (0, True, False, False, type_error),
    "ats": (1, False, False, True, ats_error),
}


def add_gwf_model(sim, name):
    gwf_name = get_model_name(name, "gwf")
    ims = flopy.mf6.ModflowIms(
        sim, filename=f"{gwf_name}.ims", outer_dvclose=1e-9, inner_dvclose=1e-10
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    sim.register_solution_package(ims, [gwf_name])
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowGwfic(gwf)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[
            [(0, 0, 0), velocity * porosity * length],
            [(0, 0, ncol - 1), 0.0],
        ],
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )


def add_prt_model(sim, prt_name, packagedata):
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=1.0, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(prt, packagedata=packagedata)
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[[0, (0, 0, int(x0 // delr)), x0, 0.5, 0.5]],
        nreleasetimes=1,
        releasetimes=[(0.0,)],
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])


def build_sim(name, ws, mf6, backward=False, ats=False):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    tdis = flopy.mf6.ModflowTdis(sim, backward=backward, perioddata=[(perlen, 1, 1.0)])
    if ats:
        tdis.ats.initialize(maxats=1, perioddata=[(0, 10.0, 1.0, perlen, 2.0, 5.0)])
    return sim


def get_prt_names(case, test):
    return [get_model_name(test.name, f"p{i}") for i in range(cases[case][0])]


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    _, gwf, exchange, ats, _ = cases[case]
    gwf_name = get_model_name(test.name, "gwf")

    gwf_sim = build_sim(test.name, gwf_ws, mf6)
    add_gwf_model(gwf_sim, test.name)

    prt_sim = build_sim(test.name, test.workspace / "prt", mf6, backward=True, ats=ats)
    if gwf:
        add_gwf_model(prt_sim, test.name)
    packagedata = [
        ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
        ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
    ]
    prt_names = get_prt_names(case, test)
    for prt_name in prt_names:
        add_prt_model(prt_sim, prt_name, None if exchange else packagedata)
    if prt_names:
        ems = flopy.mf6.ModflowEms(prt_sim, filename=f"{test.name}.ems")
        prt_sim.register_solution_package(ems, prt_names)
    if exchange:
        flopy.mf6.ModflowGwfprt(
            prt_sim,
            exgtype="GWF6-PRT6",
            exgmnamea=gwf_name,
            exgmnameb=prt_names[0],
            filename=f"{test.name}.gwfprt",
        )
    return gwf_sim, prt_sim


def check_output(case, test):
    prt_ws = test.workspace / "prt"
    error = cases[case][-1]
    if error:
        lst = " ".join((prt_ws / "mfsim.lst").read_text().split())
        assert lst.count(error) == 1
        return

    for prt_name in get_prt_names(case, test):
        end = pd.read_csv(prt_ws / f"{prt_name}.trk.csv").iloc[-1]
        assert np.allclose([end.t, end.x], [perlen, x0 - velocity * perlen])


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
        xfail=[False, cases[case][-1] is not None],
    )
    test.run()
