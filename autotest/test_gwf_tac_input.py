"""
Tests TAC input on other grids, input errors, and changes over several periods.

A row of five confined cells, 100 m on each side and 10 m thick, with a specific
storage of 1e-4 and constant heads of 8 m and 4 m at its ends. The TAC cell is
the middle cell. The water held in a confined cell is measured from its middle
(5 m).

Cases:
  - tac-disv       : DISV grid; inactive in period 2, HEAD 9 m in period 3;
                     storage of period 3 starts from 9 m, and DATA-TAC and
                     CELLSTATUS refer to the cell.
  - tac-disu       : as tac-disv, on a DISU grid.
  - tac-multi      : period 1 is steady state and makes the cell inactive (no
                     water removed); period 2 has three time steps and
                     reactivates it with a time-series HEAD of 9 m (DATA-TAC
                     empty in steps 2 and 3); period 3 makes it inactive again;
                     period 4 reactivates it with a literal HEAD of 7 m, after
                     the time series. CELLSTATUS is written only when the status
                     changes.
  - tac-dup-err    : a cell listed twice in a PERIOD block (xfail).
  - tac-xt3d-err   : HEADNBR_WEIGHTED with XT3D (xfail).
  - tac-cellid-err : a column outside the grid that would name a cell in the
                     next layer (xfail).
"""

import flopy
import numpy as np
import pytest
from flopy.utils.gridutil import get_disu_kwargs, get_disv_kwargs
from framework import TestFramework

cases = [
    "tac-disv",
    "tac-disu",
    "tac-multi",
    "tac-dup-err",
    "tac-xt3d-err",
    "tac-cellid-err",
]
ncol = 5
delr = 100.0
thick = 10.0
ss = 1.0e-4
vcell = delr * delr * thick
errors = {
    "tac-dup-err": "is listed more than once",
    "tac-xt3d-err": "cannot be used with XT3D",
    "tac-cellid-err": "is not a cell of the model grid",
}


def tac_cell(name):
    if name == "tac-disv":
        return (0, 2)
    if name == "tac-disu":
        return (2,)
    return (0, 0, 2)


def held(h):
    """Water held in a confined cell at head h."""
    return ss * vcell * (h - thick / 2.0)


def build_models(idx, test):
    name = cases[idx]
    multi = name == "tac-multi"
    nlay = 2 if name == "tac-cellid-err" else 1
    if multi:
        tdis = [(1.0, 1, 1.0), (3.0, 3, 1.0), (1.0, 1, 1.0), (1.0, 1, 1.0)]
    else:
        tdis = [(1.0, 1, 1.0)] * 3
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=len(tdis), perioddata=tdis)
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    botm = [thick * (nlay - 1 - k) for k in range(nlay)]
    top = thick * nlay
    if name == "tac-disv":
        flopy.mf6.ModflowGwfdisv(
            gwf, **get_disv_kwargs(1, 1, ncol, delr, delr, top, botm)
        )
        chd = [[(0, 0), 8.0], [(0, ncol - 1), 4.0]]
    elif name == "tac-disu":
        flopy.mf6.ModflowGwfdisu(
            gwf,
            **get_disu_kwargs(
                1, 1, ncol, np.full(ncol, delr), np.full(1, delr), top, botm
            ),
        )
        chd = [[(0,), 8.0], [(ncol - 1,), 4.0]]
    else:
        flopy.mf6.ModflowGwfdis(
            gwf, nlay=nlay, nrow=1, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
        )
        chd = [[(0, 0, 0), 8.0], [(0, 0, ncol - 1), 4.0]]
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0, xt3doptions=name == "tac-xt3d-err")
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    sto_kw = {"steady_state": {0: True}, "transient": {1: True}} if multi else {}
    if not multi:
        sto_kw = {"transient": {0: True}}
    flopy.mf6.ModflowGwfsto(gwf, save_flows=True, iconvert=0, ss=ss, sy=0.0, **sto_kw)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)

    cell = tac_cell(name)
    spd = {1: [[cell, "INACTIVE"]], 2: [[cell, "HEAD", 9.0]]}
    if multi:
        spd = {
            0: [[cell, "INACTIVE"]],
            1: [[cell, "HEAD", "hts"]],
            2: [[cell, "INACTIVE"]],
            3: [[cell, "HEAD", 7.0]],
        }
    elif name == "tac-dup-err":
        spd = {1: [[cell, "INACTIVE"], [cell, "INACTIVE"]]}
    elif name == "tac-xt3d-err":
        spd = {1: [[cell, "INACTIVE"]], 2: [[cell, "HEADNBR_WEIGHTED"]]}
    elif name == "tac-cellid-err":
        # flopy would reject the cell, so MODFLOW is left to check it
        sim.simulation_data.verify_data = False
        spd = {1: [[(0, 0, ncol), "INACTIVE"]]}
    tac = flopy.mf6.ModflowGwftac(
        gwf, cellstatus_filerecord=f"{name}.cellstatus", perioddata=spd
    )
    if multi:
        tac.ts.initialize(
            filename=f"{name}.ts",
            timeseries=[(0.0, 5.0), (1.0, 9.0), (4.0, 2.0), (6.0, 2.0)],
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
    hds = flopy.utils.HeadFile(test.workspace / f"{name}.hds")
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    status = flopy.utils.HeadFile(
        test.workspace / f"{name}.cellstatus", text="CELLSTATUS"
    )
    j = 2

    def head(kstpkper):
        return hds.get_data(kstpkper=kstpkper).ravel()[j]

    def sto(kstpkper):
        return cbc.get_data(text="STO-SS", kstpkper=kstpkper)[0].ravel()[j]

    def tac_nodes(kstpkper):
        return list(cbc.get_data(text="DATA-TAC", kstpkper=kstpkper)[0]["node"])

    if name in ("tac-disv", "tac-disu"):
        assert tac_nodes((0, 1)) == [j + 1]
        expected = ss * vcell * (9.0 - head((0, 2)))
        assert np.isclose(sto((0, 2)), expected, rtol=1e-10)
        cs = status.get_alldata().reshape(3, -1)[:, j]
        assert list(cs) == [1.0, 0.0, 1.0], cs
        return

    # tac-multi: steady period 1 removes no water
    tac = cbc.get_data(text="DATA-TAC", kstpkper=(0, 0))[0]
    assert tac["VOLREMOVED"][0] == 0.0, tac
    # period 2: the time-series HEAD of 9 m, recorded only in the first step
    tac = cbc.get_data(text="DATA-TAC", kstpkper=(0, 1))[0]
    assert np.isclose(tac["VOLADDED"][0], held(9.0), rtol=1e-10)
    assert tac_nodes((1, 1)) == [] and tac_nodes((2, 1)) == []
    # period 4: the literal HEAD of 7 m after the time series
    expected = ss * vcell * (7.0 - head((0, 3)))
    assert np.isclose(sto((0, 3)), expected, rtol=1e-10)
    # one CELLSTATUS record for each of the four changes
    cs = status.get_alldata().reshape(-1, ncol)[:, j]
    assert list(cs) == [0.0, 1.0, 0.0, 1.0], cs
    assert [k for k in status.get_kstpkper()] == [(0, 0), (0, 1), (0, 2), (0, 3)]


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
