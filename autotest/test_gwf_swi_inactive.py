"""
Test the SWI Package with cells that become inactive during a simulation.

A row of ten cells, 10 m on each side, from -20 m to 5 m, has constant heads at
its ends. SWI must not calculate flow to or from an inactive cell, whose head is
a large number that marks it as inactive.

Cases:
  - swi-inact-dry  : single-fluid without Newton; cell 5 has a bottom above the
                     water table, so NPF makes it inactive
  - swi-inact-tac  : single-fluid; the TAC Package makes cells 4 and 5 inactive
                     in period 2 and active again in period 3
  - swi-inact-conf : as swi-inact-tac, with confined cells
  - swi-inact-2f   : two-fluid with TAC, which is not supported and stops with
                     an error

Checks:
  - Only the expected cells are inactive.
  - The other heads are within the range of the constant heads.
  - The model budget closes in every time step.
  - The volumes TAC reports are for all of the water in a cell, including the
    saltwater, as the input guide states.
"""

import pathlib as pl

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["swi-inact-dry", "swi-inact-tac", "swi-inact-conf", "swi-inact-2f"]
nper, nstp, ncol = 3, 5, 10
delr = 10.0
top, botm = 5.0, -20.0
sy = 0.2
hfresh = (0.1, 0.9)
off = (3, 4)


def add_gwf(sim, name, fluid):
    dry = name == "swi-inact-dry"
    icelltype = 0 if name == "swi-inact-conf" else 1
    gwf = flopy.mf6.ModflowGwf(
        sim, modelname=fluid, newtonoptions=None if dry else "newton"
    )
    bot = np.full((1, 1, ncol), botm)
    if dry:
        bot[0, 0, 4] = 2.0
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=ncol, delr=delr, delc=delr, top=top, botm=bot
    )
    ends = hfresh if fluid == "f" else (0.0, 0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=np.linspace(*ends, ncol))
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=icelltype, k=10.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=icelltype, ss=0.0, sy=sy, transient={0: True})
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[[(0, 0, 0), ends[0]], [(0, 0, ncol - 1), ends[1]]],
    )
    flopy.mf6.ModflowGwfswi(gwf)
    if not dry:
        flopy.mf6.ModflowGwftac(
            gwf,
            perioddata={
                1: [[(0, 0, j), "inactive"] for j in off],
                2: [[(0, 0, 3), "headprevious"], [(0, 0, 4), "head", 0.5]],
            },
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{fluid}.hds",
        budget_filerecord=f"{fluid}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        printrecord=[("BUDGET", "ALL")],
    )


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(5.0, nstp, 1.0)] * nper)
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        inner_dvclose=1e-10,
        rcloserecord=[1e-8, "strict"],
        outer_maximum=500,
        inner_maximum=100,
        linear_acceleration="bicgstab",
    )
    add_gwf(sim, name, "f")
    if name == "swi-inact-2f":
        add_gwf(sim, name, "s")
        flopy.mf6.ModflowSwiswi(sim, exgtype="SWI6-SWI6", exgmnamea="f", exgmnameb="s")
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    ws = pl.Path(test.workspace)
    if name == "swi-inact-2f":
        text = " ".join((ws / "mfsim.lst").read_text().split())
        assert "is not available because the cell uses the SWI formulation" in text
        return

    h = flopy.utils.HeadFile(ws / "f.hds").get_alldata()[:, 0, 0, :]
    assert h.shape[0] == nper * nstp
    inactive = np.abs(h) > 1e20
    expected = np.zeros_like(inactive)
    if name == "swi-inact-dry":
        expected[:, 4] = True
    else:
        expected[np.ix_(range(nstp, 2 * nstp), off)] = True
    assert np.array_equal(inactive, expected), h
    active = h[~inactive]
    assert np.all((active >= hfresh[0] - 1e-6) & (active <= hfresh[1] + 1e-6)), h

    budget = flopy.utils.Mf6ListBudget(ws / "f.lst").get_incremental()
    assert len(budget) == nper * nstp
    assert np.all(np.abs(budget["PERCENT_DISCREPANCY"]) <= 0.01), budget

    if name == "swi-inact-tac":
        cbc = flopy.utils.CellBudgetFile(ws / "f.cbc", precision="double")
        rec = cbc.get_data(kstpkper=(0, 1), text="DATA-TAC")[0]
        assert sorted(rec["node"]) == [n + 1 for n in off]
        water = sy * delr * delr * (h[nstp - 1, rec["node"] - 1] - botm)
        np.testing.assert_allclose(rec["VOLREMOVED"], water, rtol=1e-4)


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        xfail=name == "swi-inact-2f",
    )
    test.run()
