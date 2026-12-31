"""
Test backward tracking with inflow from the SFR, LAK and MAW packages.

Water flows along a one-row confined strip, from a well at the left end
to a constant head at the right end. A stream, lake or well adds inflow
to one cell partway. Particles are released downstream at several heights.

If the inflow is assigned to the top face with IFLOWFACE, the lower
particles pass below the water that entered there, and the others end at
the top where and when their water entered. Below the top, a particle
keeps the same share of the flow beneath it: z * Q(x) is constant, where
Q is the flow along the strip.

Without a face the inflow is spread through the cell, so heights don't
change. The cell is a weak source, where a particle stops if told to.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "bka"

ncol, delr, delc, top = 20, 10.0, 10.0, 10.0
porosity = 0.1
perlen = 1000.0
inflow = 4.0  # at the left end
jsrc = 8  # column with the stream, lake or well
x0, y0 = 155.0, 5.0
heights = [1.0, 8.0, 9.5]

TOP = -1
BOUNDARY, WEAK_SOURCE, NO_EXIT = 2, 4, 5

# name: (package, IFLOWFACE)
cases = {
    f"{package}_{suffix}": (package, face)
    for package in ["sfr", "lak", "maw"]
    for suffix, face in [("top", TOP), ("none", None)]
}


def add_package(gwf, package, face):
    cellid = (0, 0, jsrc)
    aux = [] if face is None else [face]
    kwargs = {
        "pname": package,
        "auxiliary": None if face is None else ["iflowface"],
    }
    if package == "sfr":
        reach = [delr, 1.0, 0.001, top + 10.0, 1.0, 0.01, 0.03, 0, 1.0, 0]
        flopy.mf6.ModflowGwfsfr(
            gwf,
            nreaches=1,
            packagedata=[[0, cellid, *reach, *aux]],
            connectiondata=[[0]],
            perioddata=[[0, "inflow", 1000.0]],
            **kwargs,
        )
    elif package == "lak":
        flopy.mf6.ModflowGwflak(
            gwf,
            surfdep=0.0,
            nlakes=1,
            packagedata=[[0, top + 20.0, 1, *aux]],
            connectiondata=[[0, 0, cellid, "vertical", 0.002, 0.0, 0.0, 0.0, 0.0]],
            perioddata=[[0, "status", "constant"]],
            **kwargs,
        )
    else:
        flopy.mf6.ModflowGwfmaw(
            gwf,
            nmawwells=1,
            packagedata=[[0, 0.1, 0.0, top, "thiem", 1, *aux]],
            connectiondata=[[0, 0, cellid, top, 0.0, 0.0, 0.0]],
            perioddata=[[0, "rate", 2.0]],
            **kwargs,
        )


def build_gwf_sim(name, ws, mf6, package, face):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=delc, top=top, botm=0.0
    )
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 0), inflow]])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, ncol - 1), top]])
    add_package(gwf, package, face)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(sim, backward=True, perioddata=[(perlen, 1, 1.0)])
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt, nrow=1, ncol=ncol, delr=delr, delc=delc, top=top, botm=0.0
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    # the first package passes weak sources, the second stops at them
    for i, stop in enumerate([False, True]):
        flopy.mf6.ModflowPrtprp(
            prt,
            pname=f"prp{i + 1}",
            filename=f"{prt_name}_{i + 1}.prp",
            nreleasepts=len(heights),
            packagedata=[
                [j, (0, 0, int(x0 // delr)), x0, y0, z] for j, z in enumerate(heights)
            ],
            nreleasetimes=1,
            releasetimes=[(perlen,)],
            exit_solve_tolerance=1e-10,
            stop_at_weak_sink=stop,
        )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(case, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    return (
        build_gwf_sim(test.name, gwf_ws, mf6, *cases[case]),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6),
    )


def expected_end(q, z0, face, stop):
    """Status, travel time, x and z where a track ends, if inflow q enters partway."""
    storage = porosity * delc * top  # water per unit length
    total = inflow + q
    xsrc = jsrc * delr
    t_src = (x0 - xsrc - delr) * storage / total  # on reaching the cell
    if face is None:
        if stop:
            return WEAK_SOURCE, t_src, xsrc + delr, z0
        z = z0
    elif z0 * total > top * inflow:
        # flow along the strip where the particle's water entered
        q_top = z0 * total / top
        t = t_src + storage * delr / q * np.log(total / q_top)
        return BOUNDARY, t, xsrc + delr * (q_top - inflow) / q, top
    else:
        z = z0 * total / inflow
    # ends on entering the well's cell, which has no exit face
    t = t_src + storage * delr / q * np.log(total / inflow)
    t += (xsrc - delr) * storage / inflow
    return NO_EXIT, t, delr, z


def check_output(case, test):
    package, face = cases[case]
    gwf_name = get_model_name(test.name, "gwf")
    prt_name = get_model_name(test.name, "prt")
    bud = flopy.utils.CellBudgetFile(test.workspace / "gwf" / f"{gwf_name}.bud")
    q = bud.get_data(text=package.upper())[0]["q"][0]
    assert q > 1.0

    pls = pd.read_csv(test.workspace / "prt" / f"{prt_name}.trk.csv")
    ends = pls[pls.ireason == 3].set_index(["iprp", "irpt"])
    assert len(ends) == 2 * len(heights)
    for (iprp, irpt), end in ends.iterrows():
        istatus, *expected = expected_end(q, heights[irpt - 1], face, iprp == 2)
        assert end.istatus == istatus
        travel = end.trelease - end.t
        assert np.allclose([travel, end.x, end.z], expected, rtol=0, atol=1e-5)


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
