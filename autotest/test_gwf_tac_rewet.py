"""
Tests that NPF rewetting does not reactivate a cell TAC holds inactive.

A row of five convertible cells, 100 m on each side, from 0 m to 10 m, has
constant heads of 8 m and 4 m at its ends, specific yield, and rewetting with
a WETDRY of 0.5 m in every cell, so the heads beside the middle cell are high
enough to rewet it. There are three stress periods of one 1-day time step.

Cases:
  - tac-rw       : the middle cell is inactive in period 2 and reactivated with
                   HEAD 7 m in period 3; its head is HNOFLO in period 2, and its
                   storage in period 3 starts from 7 m.
  - tac-rw-istat : the middle cell is inactive from the start (ISTATUS) and
                   reactivated with HEAD 7 m in period 3; its head is HNOFLO in
                   periods 1 and 2.

The guards on the NPF time-step advance loops (old head set to the bottom, head
set to HDRY on an ATS retry) are not exercised: they act only on the old head
of an inactive cell or on a retried step.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["tac-rw", "tac-rw-istat"]
nper = 3
ncol = 5
hnoflo = 1.0e30
sy = 0.1
area = 100.0 * 100.0
hreact = 7.0
cell = (0, 0, 2)


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(sim, inner_dvclose=1e-10, outer_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,
        k=1.0,
        wetdry=0.5,
        rewet_record=[("WETFCT", 1.0, "IWETIT", 1, "IHDWET", 0)],
    )
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(
        gwf, save_flows=True, iconvert=1, ss=0.0, sy=sy, transient={0: True}
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, ncol - 1), 4.0]]
    )
    if name == "tac-rw-istat":
        istatus = [[[1, 1, 0, 1, 1]]]
        flopy.mf6.ModflowGwftac(
            gwf, istatus=istatus, perioddata={2: [[cell, "HEAD", hreact]]}
        )
    else:
        flopy.mf6.ModflowGwftac(
            gwf,
            perioddata={1: [[cell, "INACTIVE"]], 2: [[cell, "HEAD", hreact]]},
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "LAST")],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    heads = flopy.utils.HeadFile(test.workspace / f"{name}.hds").get_alldata()
    hcell = [heads[k][cell] for k in range(nper)]
    assert hcell[1] == hnoflo
    if name == "tac-rw-istat":
        assert hcell[0] == hnoflo
    assert 4.0 < hcell[2] < 8.0

    # storage of period 3 starts from the reactivation head
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    sto = cbc.get_data(text="STO-SY", kstpkper=(0, 2))[0]
    assert np.isclose(sto[cell], sy * area * (hreact - hcell[2]), rtol=1e-10)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
