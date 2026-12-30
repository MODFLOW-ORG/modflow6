"""
Tests the TAC Package: deactivating and reactivating a cell of a GWF model.

A row of five cells, 100 m on each side and 10 m thick, has constant heads of
8 m and 4 m at its ends. There are three stress periods of one 1-day time step.
The middle cell is changed by TAC. Each reactivated cell must reconnect (its
head moves away from the reactivation head) and its storage in period 3 must
start from the reactivation head.

Cases:
  - tac-head     : confined; inactive in period 2, reactivated with HEAD 9 m in
                   period 3; the saturation is zero while inactive and one
                   after reactivation.
  - tac-prev     : confined; inactive in period 2, reactivated with HEADPREVIOUS
                   in period 3 (the head at the end of period 1).
  - tac-istat    : confined; inactive from the start (ISTATUS), reactivated with
                   HEAD 9 m in period 3.
  - tac-ts       : as tac-head, with HEAD from a time series.
  - tac-conv     : as tac-head, with a convertible cell and specific yield.
  - tac-idom     : as tac-head, on a grid whose first row has IDOMAIN 0, so the
                   user and reduced node numbers differ.
  - tac-xt3d     : as tac-head, with XT3D, whose cached terms for confined
                   connections must be rebuilt after the reactivation.
  - tac-inact-err: made inactive twice (xfail).
  - tac-act-err  : an active cell reactivated (xfail).
  - tac-prev-err : HEADPREVIOUS for a cell inactive from the start (xfail).
  - tac-thick-err: a cell inactive from the start that uses THICKSTRT (xfail).
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "tac-head",
    "tac-prev",
    "tac-istat",
    "tac-ts",
    "tac-conv",
    "tac-idom",
    "tac-xt3d",
    "tac-inact-err",
    "tac-act-err",
    "tac-prev-err",
    "tac-thick-err",
]
nper = 3
ncol = 5
delr = 100.0
top = 10.0
botm = 0.0
area = delr * delr
ss = 1.0e-4
sy = 0.1
hreact = 9.0
hnoflo = 1.0e30
errors = {
    "tac-inact-err": "is made INACTIVE but is already inactive",
    "tac-act-err": "but is already active",
    "tac-prev-err": "has no previous head",
    "tac-thick-err": "uses THICKSTRT",
}


def model_row(name):
    """Row of the active cells; the first row is removed in tac-idom."""
    return 1 if name == "tac-idom" else 0


def tac_input(name, cell):
    """Return ISTATUS and the period entries for a case."""
    nrow = model_row(name) + 1
    istatus = None
    spd = {}
    if name in ("tac-head", "tac-conv", "tac-idom", "tac-xt3d"):
        spd[1] = [[cell, "INACTIVE"]]
        spd[2] = [[cell, "HEAD", hreact]]
    elif name == "tac-ts":
        spd[1] = [[cell, "INACTIVE"]]
        spd[2] = [[cell, "HEAD", "hts"]]
    elif name == "tac-prev":
        spd[1] = [[cell, "INACTIVE"]]
        spd[2] = [[cell, "HEADPREVIOUS"]]
    elif name in ("tac-istat", "tac-prev-err", "tac-thick-err"):
        istatus = np.ones((1, nrow, ncol), dtype=int)
        istatus[cell] = 0
        if name in ("tac-istat", "tac-thick-err"):
            spd[2] = [[cell, "HEAD", hreact]]
        else:
            spd[1] = [[cell, "HEADPREVIOUS"]]
    elif name == "tac-inact-err":
        spd[1] = [[cell, "INACTIVE"]]
        spd[2] = [[cell, "INACTIVE"]]
    elif name == "tac-act-err":
        spd[1] = [[cell, "HEAD", hreact]]
    return istatus, spd


def build_models(idx, test):
    name = cases[idx]
    row = model_row(name)
    nrow = row + 1
    cell = (0, row, 2)
    conv = name == "tac-conv"
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    accel = "BICGSTAB" if name == "tac-xt3d" else "CG"
    flopy.mf6.ModflowIms(
        sim, inner_dvclose=1e-10, outer_dvclose=1e-10, linear_acceleration=accel
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    idomain = np.ones((1, nrow, ncol), dtype=int)
    idomain[0, :row, :] = 0
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=1,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delr,
        top=top,
        botm=botm,
        idomain=idomain,
    )
    xt3d = {"xt3doptions": True} if name == "tac-xt3d" else {}
    thick = name == "tac-thick-err"
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=-1 if thick else int(conv),
        thickstrt=thick,
        k=1.0,
        save_flows=True,
        save_saturation=True,
        **xt3d,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    flopy.mf6.ModflowGwfsto(
        gwf,
        save_flows=True,
        iconvert=int(conv),
        ss=0.0 if conv else ss,
        sy=sy if conv else 0.0,
        transient={0: True},
    )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, row, 0), 8.0], [(0, row, ncol - 1), 4.0]]
    )
    istatus, spd = tac_input(name, cell)
    kwargs = {} if istatus is None else {"istatus": istatus}
    tac = flopy.mf6.ModflowGwftac(gwf, perioddata=spd, **kwargs)
    if name == "tac-ts":
        tac.ts.initialize(
            filename=f"{name}.ts",
            timeseries=[(0.0, 5.0), (2.0, hreact), (3.0, hreact)],
            time_series_namerecord="hts",
            interpolation_methodrecord="stepwise",
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    if name in errors:
        listing = (test.workspace / "mfsim.lst").read_text()
        assert errors[name] in listing
        return
    cell = (0, model_row(name), 2)
    heads = flopy.utils.HeadFile(test.workspace / f"{name}.hds").get_alldata()
    hcell = np.array([heads[k][cell] for k in range(nper)])
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    sto = cbc.get_data(text="STO-SY" if name == "tac-conv" else "STO-SS")

    # inactive in period 2, and in period 1 when inactive from the start
    assert hcell[1] == hnoflo
    if name == "tac-istat":
        assert hcell[0] == hnoflo
    else:
        assert 4.0 < hcell[0] < 8.0

    # no storage change in a period the cell is inactive
    assert sto[1][cell] == 0.0

    # saturation is zero while inactive and restored on reactivation
    sat = cbc.get_data(text="DATA-SAT")
    node = cell[1] * ncol + cell[2] + 1
    satcell = [s["sat"][s["node"] == node] for s in sat]
    assert satcell[1].size == 1 and satcell[1][0] == 0.0, satcell
    if name == "tac-conv":
        assert np.isclose(satcell[2][0], hcell[2] / (top - botm))
    else:
        assert satcell[2][0] == 1.0

    # the reactivated cell reconnects and drains toward the constant heads
    hstart = hcell[0] if name == "tac-prev" else hreact
    assert 4.0 < hcell[2] < hstart

    # storage of period 3 starts from the reactivation head
    coef = sy * area if name == "tac-conv" else ss * area * (top - botm)
    expected = coef * (hstart - hcell[2]) / 1.0
    assert np.isclose(sto[2][cell], expected, rtol=1e-10, atol=1e-12)


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=name.endswith("-err"),
    )
    test.run()
