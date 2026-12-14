"""
Tests a mixed (AUXMIXED) sink, which withdraws water at the lower of its
auxiliary concentration and the cell concentration (#3336).

Two cells. A constant head supplies water at 100 g/m3 to the first cell, and a
well in the second cell withdraws it. The second cell gains the solute that the
well does not remove, so its concentration rises linearly and is compared with
the exact result.

Cases:
  - ssm07a : auxiliary concentration of zero; the well removes no solute.
  - ssm07b : auxiliary concentration of 50 g/m3, below the cell concentration;
             the well removes water at 50 g/m3.
  - ssm07c : auxiliary concentration of 150 g/m3, above the cell concentration;
             the well removes water at the cell concentration.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["ssm07a", "ssm07b", "ssm07c"]
caux = [0.0, 50.0, 150.0]
cin = 100.0
qwel = 1.0  # m3/d
porosity = 0.3
delr = delc = 10.0
top, bot = 10.0, 0.0
perlen, nstp = 100.0, 10


def build_models(idx, test):
    ws = test.workspace
    sim = flopy.mf6.MFSimulation(sim_name=cases[idx], sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, perioddata=[(perlen, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    dis = {"nlay": 1, "nrow": 1, "ncol": 2, "delr": delr, "delc": delc}
    dis.update(top=top, botm=bot)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0)
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data=[[(0, 0, 0), top, cin]],
        auxiliary="CONCENTRATION",
        pname="CHD-1",
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data=[[(0, 0, 1), -qwel, caux[idx]]],
        auxiliary="CONCENTRATION",
        pname="WEL-1",
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imt = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=cin)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtmst(gwt, porosity=porosity)
    flopy.mf6.ModflowGwtssm(
        gwt,
        sources=[
            ["CHD-1", "AUX", "CONCENTRATION"],
            ["WEL-1", "AUXMIXED", "CONCENTRATION"],
        ],
    )
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="gwt.ucn",
        saverecord=[("CONCENTRATION", "LAST")],
        printrecord=[("BUDGET", "LAST")],
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim, None


def check_output(idx, test):
    ws = test.workspace
    conc = flopy.utils.HeadFile(ws / "gwt.ucn", text="CONCENTRATION").get_data()
    # -- the well removes water at the lower of the two concentrations, and
    #    the first cell stays at the inflow concentration
    cwel = min(caux[idx], cin)
    vpore = porosity * delr * delc * (top - bot)
    expected = cin + qwel * (cin - cwel) * perlen / vpore
    assert np.isclose(conc[0, 0, 0], cin), f"first cell {conc[0, 0, 0]}"
    assert np.isclose(conc[0, 0, 1], expected), (
        f"second cell {conc[0, 0, 1]}, expected {expected}"
    )
    budget = flopy.utils.Mf6ListBudget(
        ws / "gwt.lst", budgetkey="MASS BUDGET FOR ENTIRE MODEL"
    )
    rates = budget.get_dataframes(start_datetime=None)[0].iloc[-1]
    assert np.isclose(rates["WEL_OUT"], qwel * cwel), (
        f"well removes {rates['WEL_OUT']} g/d, expected {qwel * cwel}"
    )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
    )
    test.run()
