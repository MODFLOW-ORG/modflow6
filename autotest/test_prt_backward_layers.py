"""
Test backward tracking through a flow model with several layers.

Three layers, one row. The top layer is dry. Constant heads at both
ends of the lower two layers drive uniform horizontal flow from left
to right. A particle is released in each of the lower layers. Both
should travel left at the seepage velocity, as the dry cells are
above them.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtbklay"
cases = [simname]

nlay, nrow, ncol = 3, 1, 11
delr, delc = 10.0, 1.0
top, botm = 30.0, [20.0, 10.0, 0.0]
perlen = 10.0
hleft, hright = 18.0, 14.0
k = 10.0
porosity = 0.1
velocity = k * (hleft - hright) / (delr * (ncol - 1)) / porosity

# release points in layers 2 and 3: cellid, x, y, z
x0 = 75.0
releasepts = [
    [0, (1, 0, 7), x0, 0.5, 15.0],
    [1, (2, 0, 7), x0, 0.5, 5.0],
]


def build_gwf_sim(name, ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf_name = get_model_name(name, "gwf")
    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwf_name, save_flows=True)
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
    )
    # the initial head is below the bottom of layer 1, so layer 1 goes dry
    flopy.mf6.ModflowGwfic(gwf, strt=hleft)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=[1, 0, 0],
        k=k,
        save_specific_discharge=True,
        save_saturation=True,
    )
    chd = [[(lay, 0, 0), hleft] for lay in (1, 2)]
    chd += [[(lay, 0, ncol - 1), hright] for lay in (1, 2)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{gwf_name}.hds",
        budget_filerecord=f"{gwf_name}.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim


def build_prt_sim(name, gwf_ws, prt_ws, mf6):
    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, 1, 1.0)])
    gwf_name = get_model_name(name, "gwf")
    prt_name = get_model_name(name, "prt")
    prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
    flopy.mf6.ModflowPrtdis(
        prt,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
    )
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtfmi(
        prt,
        backward=True,
        packagedata=[
            ("GWFHEAD", gwf_ws / f"{gwf_name}.hds"),
            ("GWFBUDGET", gwf_ws / f"{gwf_name}.bud"),
        ],
    )
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(releasepts),
        packagedata=releasepts,
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-5,
    )
    flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])
    ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
    sim.register_solution_package(ems, [prt_name])
    return sim


def build_models(idx, test):
    mf6 = test.targets["mf6"]
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    return (
        build_gwf_sim(test.name, gwf_ws, mf6),
        build_prt_sim(test.name, gwf_ws, prt_ws, mf6),
    )


def check_output(idx, test):
    name = test.name
    heads = flopy.utils.HeadFile(
        test.workspace / "gwf" / f"{get_model_name(name, 'gwf')}.hds"
    ).get_data()
    assert np.all(heads[0] == -1e30), "layer 1 should be dry"
    assert np.all(heads[1:] > 0.0), "layers 2 and 3 should be wet"

    pls = pd.read_csv(test.workspace / "prt" / f"{get_model_name(name, 'prt')}.trk.csv")
    ends = pls.groupby("irpt").last()
    assert (ends.istatus == 10).all(), ends
    assert list(ends.ilay) == [2, 3]
    assert np.allclose(ends.t, perlen)
    assert np.allclose(ends.x, x0 - velocity * perlen, atol=1e-4), ends
    assert np.allclose(ends.z, [pt[-1] for pt in releasepts], atol=1e-4), ends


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
