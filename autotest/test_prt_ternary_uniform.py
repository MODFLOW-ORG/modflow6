"""
A particle tracked with the ternary method in exactly uniform flow.

Every cell of a 10x10 DISV grid is a CHD with head linear in x - y, so
flow runs along the diagonal with the same velocity everywhere. Some
subcells then have a velocity gradient of exactly zero in one canonical
direction and a nonzero one in the other. The particle, released at a
cell center on the diagonal, should travel down the diagonal and leave
the grid without a floating point exception.
"""

from pathlib import Path

import flopy
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtunif"
cases = [simname]
nrow = ncol = 10
top, botm = 1.0, [0.0]
perlen, nstp = 1.0, 20
porosity = 0.1
TERM_NO_EXITS = 5
release_cell = 1 * ncol + 1  # cell (1, 1), 0-based
release_xy = (1.5, 8.5)


def build_models(test):
    mf6 = test.targets["mf6"]
    disv_kwargs = get_disv_kwargs(
        nlay=1, nrow=nrow, ncol=ncol, delr=1.0, delc=1.0, tp=top, botm=botm
    )

    gwf_sim = flopy.mf6.MFSimulation(
        sim_name=test.name, exe_name=mf6, sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(gwf_sim, nper=1, perioddata=[(perlen, nstp, 1.0)])
    gwfname = get_model_name(test.name, "gwf")
    gwf = flopy.mf6.ModflowGwf(gwf_sim, modelname=gwfname, save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, **disv_kwargs)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    chd = []
    for i in range(nrow):
        for j in range(ncol):
            s = (j + 0.5) - (nrow - i - 0.5)
            chd.append([(0, i * ncol + j), 20.0 - s])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(gwf_sim)

    prt_ws = Path(test.workspace) / "prt"
    prt_sim = flopy.mf6.MFSimulation(sim_name=test.name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(prt_sim, nper=1, perioddata=[(perlen, nstp, 1.0)])
    prtname = get_model_name(test.name, "prt")
    prt = flopy.mf6.ModflowPrt(prt_sim, modelname=prtname)
    flopy.mf6.ModflowPrtdisv(prt, **disv_kwargs)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=1,
        packagedata=[[0, (0, release_cell), *release_xy, 0.5]],
        perioddata={0: [("FIRST",)]},
        dev_forceternary=True,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        pname="oc",
        trackcsv_filerecord=[f"{prtname}.trk.csv"],
    )
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", Path(test.workspace) / f"{gwfname}.hds"),
            ("GWFBUDGET", Path(test.workspace) / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(prt_sim, pname="ems", filename=f"{prtname}.ems")
    prt_sim.register_solution_package(ems, [prt.name])
    return gwf_sim, prt_sim


def check_output(test):
    prtname = get_model_name(test.name, "prt")
    trk = pd.read_csv(Path(test.workspace) / "prt" / f"{prtname}.trk.csv")
    assert (trk.t.diff().dropna() >= 0).all()
    # the particle passes through every cell on the diagonal, in order
    diagonal = [i * ncol + i + 1 for i in range(1, nrow)]
    visited = trk.icell.drop_duplicates().tolist()
    assert [c for c in visited if c in diagonal] == diagonal, visited
    # and ends in the bottom right corner cell, which has no outflow face
    last = trk.iloc[-1]
    assert last.icell == nrow * ncol, last
    assert last.istatus == TERM_NO_EXITS, last


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=build_models,
        check=check_output,
        targets=targets,
        compare=None,
    )
    test.run()
