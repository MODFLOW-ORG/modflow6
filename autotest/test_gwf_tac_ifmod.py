"""
Tests a TAC cell next to a GWF-GWF exchange that uses the interface model.

A row of six convertible cells, 100 m on each side, from 0 m to 10 m, has
constant heads of 8 m and 4 m at its ends, specific yield, and rewetting with a
WETDRY of 0.5 m in every cell. The reference model holds all six cells; the
same row is also split into a left and a right model of three cells each,
joined by an exchange with the interface model on. Cell 3, the last cell of the
left model, is made inactive in period 2 and reactivated with HEAD 7 m in
period 3, in the reference and the left model. There are three stress periods
of one 1-day time step.

The heads of the split models must equal the reference heads, and the TAC cell
must be inactive (HNOFLO) in period 2: the interface model has to read the TAC
status of the left model, or it rewets its copy of the cell.

Reused by test_par_gwf_tac.py, which runs the three models on three processes.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["tac-ifmod"]
nper = 3
delr = 100.0
hnoflo = 1.0e30
names = {"ref": "ref", "left": "left", "right": "right"}


def add_model(sim, name, ncol, chd, tac_col):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=delr, delc=delr, top=10.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,
        k=1.0,
        wetdry=0.5,
        rewet_record=[("WETFCT", 1.0, "IWETIT", 1, "IHDWET", 0)],
    )
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=0.1, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    if tac_col is not None:
        cell = (0, 0, tac_col)
        flopy.mf6.ModflowGwftac(
            gwf, perioddata={1: [[cell, "INACTIVE"]], 2: [[cell, "HEAD", 7.0]]}
        )
    flopy.mf6.ModflowGwfoc(
        gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "ALL")]
    )


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(
        sim_name=cases[idx], sim_ws=test.workspace, exe_name="mf6"
    )
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        linear_acceleration="BICGSTAB",
    )
    add_model(sim, names["ref"], 6, [[(0, 0, 0), 8.0], [(0, 0, 5), 4.0]], 2)
    add_model(sim, names["left"], 3, [[(0, 0, 0), 8.0]], 2)
    add_model(sim, names["right"], 3, [[(0, 0, 2), 4.0]], None)
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        exgmnamea=names["left"],
        exgmnameb=names["right"],
        nexg=1,
        exchangedata=[[(0, 0, 2), (0, 0, 0), 1, delr / 2, delr / 2, delr]],
        dev_interfacemodel_on=True,
    )
    return sim, None


def check_output(idx, test):
    def heads(name):
        hds = flopy.utils.HeadFile(test.workspace / f"{name}.hds")
        return hds.get_alldata()[:, 0, 0, :]

    ref = heads(names["ref"])
    split = np.hstack([heads(names["left"]), heads(names["right"])])
    assert ref[1, 2] == hnoflo
    assert split[1, 2] == hnoflo
    assert np.allclose(split, ref, rtol=0.0, atol=1e-6), (split, ref)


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
