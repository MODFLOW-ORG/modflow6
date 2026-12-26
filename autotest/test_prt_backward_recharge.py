"""
Test the warning for recharge without IFLOWFACE when tracking backward.

A one-row confined strip of uniform recharge, with no flow at x = 0 and
a constant head at the right end. Recharge assigned to the top face ends
a backward track at the top of the cell. Recharge without a face is
spread through the cell and can't, so a backward run warns once for each
package with any. Recharge is from lists, arrays or the unsaturated zone.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "bkr"

ncol, delr, top = 20, 10.0, 10.0
N = 0.01
porosity = 0.1
x0, z0 = 155.0, 5.0
perlen = 1000.0

TOP = -1
BOUNDARY = 2

# name: (backward, packages, names of packages warned of)
# Packages are (type, name, rate, IFLOWFACE by column)
# IFLOWFACE is None if the package has no such auxiliary variable
cases = {
    "top": (True, [("rch", "r1", N, [TOP] * ncol)], []),
    "none": (True, [("rch", "r1", N, None)], ["R1"]),
    "zero": (True, [("rch", "r1", N, [0] * ncol)], ["R1"]),
    "some": (True, [("rch", "r1", N, [0] + [TOP] * (ncol - 1))], ["R1"]),
    "two": (
        True,
        [("rch", "r1", N / 2, [TOP] * ncol), ("rch", "r2", N / 2, None)],
        ["R2"],
    ),
    "out": (
        True,
        [("rch", "r1", N, [TOP] * ncol), ("rch", "r2", -N / 10, None)],
        [],
    ),
    "fwd": (False, [("rch", "r1", N, None)], []),
    "arr_top": (True, [("rcha", "r1", N, [TOP] * ncol)], []),
    "arr_none": (True, [("rcha", "r1", N, None)], ["R1"]),
    "uzf_top": (True, [("uzf", "u1", N, [TOP] * ncol)], []),
    "uzf_none": (True, [("uzf", "u1", N, None)], ["U1"]),
}


def add_recharge(gwf, kind, pname, rate, faces):
    kwargs = {
        "pname": pname,
        "filename": f"{gwf.name}.{pname}",
        "auxiliary": ["iflowface"] if faces else None,
    }
    aux = [[face] for face in faces] if faces else [[]] * ncol
    if kind == "rch":
        data = [[(0, 0, j), rate, *aux[j]] for j in range(ncol)]
        flopy.mf6.ModflowGwfrch(gwf, stress_period_data=data, **kwargs)
    elif kind == "rcha":
        if faces:
            kwargs["aux"] = [[faces]]
        flopy.mf6.ModflowGwfrcha(gwf, recharge=rate, **kwargs)
    else:
        flopy.mf6.ModflowGwfuzf(
            gwf,
            nuzfcells=ncol,
            packagedata=[
                [j, (0, 0, j), 1, -1, 0.1, 1.0, 0.05, 0.35, 0.1, 4.0]
                for j in range(ncol)
            ],
            perioddata=[[j, rate, 0, 0, 0, 0, 0, 0, *aux[j]] for j in range(ncol)],
            **kwargs,
        )


def build_gwf_sim(name, ws, mf6, packages):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=top, botm=0.0
    )
    # confined, with heads below the top so the unsaturated zone can drain
    head = 0.5 * top
    flopy.mf6.ModflowGwfic(gwf, strt=head)
    flopy.mf6.ModflowGwfnpf(
        gwf, k=100.0, save_specific_discharge=True, save_saturation=True
    )
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, ncol - 1), head]])
    for package in packages:
        add_recharge(gwf, *package)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6, backward):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    # more than one step, to check that the warning isn't repeated
    flopy.mf6.ModflowTdis(sim, backward=backward, perioddata=[(perlen, 3, 1.0)])
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=1.0, top=top, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=1,
        packagedata=[[0, (0, 0, int(x0 // delr)), x0, 0.5, z0]],
        nreleasetimes=1,
        releasetimes=[(perlen if backward else 0.0,)],
        exit_solve_tolerance=1e-5,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    backward, packages, _ = cases[case]
    return (
        build_gwf_sim(test.name, gwf_ws, mf6, packages),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6, backward),
    )


def check_output(case, test):
    prt_ws = test.workspace / "prt"
    _, packages, warned = cases[case]
    lst = " ".join((prt_ws / "mfsim.lst").read_text().split())
    assert lst.count("without IFLOWFACE") == len(warned)
    for pname in warned:
        assert f"Package '{pname}' has recharge without IFLOWFACE" in lst

    if case.endswith("top"):
        pls = pd.read_csv(prt_ws / f"{get_model_name(test.name, 'prt')}.trk.csv")
        end = pls.iloc[-1]
        assert end.istatus == BOUNDARY
        t_top = porosity * top / N * np.log(top / z0)
        travel = end.trelease - end.t
        assert np.allclose([travel, end.x, end.z], [t_top, x0 * z0 / top, top])


@pytest.mark.parametrize("case", cases)
def test_mf6model(case, function_tmpdir, targets):
    test = TestFramework(
        name=f"{simname}_{case}",
        workspace=function_tmpdir,
        build=lambda t: build_models(case, t),
        check=lambda t: check_output(case, t),
        targets=targets,
        compare=None,
    )
    test.run()
