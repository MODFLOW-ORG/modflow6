"""
Tests a mixed (AUXMIXED) sink, which withdraws water at the lower of its
auxiliary value and the cell concentration or temperature (#3336).

Two cells. A constant head supplies water at 100 g/m3 (or 20 or 5 degrees C) to
the first cell, and a well in the second cell withdraws it. The second cell gains
the solute or heat that the well does not remove, so its concentration or
temperature changes linearly and is compared with the exact result.

Cases:
  - ssm07a : GWT, auxiliary concentration of zero; the well removes no solute.
  - ssm07b : GWT, auxiliary concentration of 50 g/m3, below the cell
             concentration; the well removes water at 50 g/m3.
  - ssm07c : GWT, auxiliary concentration of 150 g/m3, above the cell
             concentration; the well removes water at the cell concentration.
  - ssm07d : GWE, auxiliary temperature of 10 degrees C, below the cell
             temperature; the well removes water at 10 degrees C.
  - ssm07e : GWE, auxiliary temperature of -2 degrees C, below the cell
             temperature; the well removes water at -2 degrees C, since a
             temperature below zero is valid.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["ssm07a", "ssm07b", "ssm07c", "ssm07d", "ssm07e"]
caux = [0.0, 50.0, 150.0, 10.0, -2.0]
cin = [100.0, 100.0, 100.0, 20.0, 5.0]
energy = [False, False, False, True, True]
qwel = 1.0  # m3/d
porosity = 0.3
rhow, cpw = 1000.0, 4184.0  # kg/m3, J/kg/C
rhos, cps = 2650.0, 900.0  # kg/m3, J/kg/C
delr = delc = 10.0
top, bot = 10.0, 0.0
perlen, nstp = 100.0, 10


def build_models(idx, test):
    ws = test.workspace
    tsp = "TEMPERATURE" if energy[idx] else "CONCENTRATION"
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
        stress_period_data=[[(0, 0, 0), top, cin[idx]]],
        auxiliary=tsp,
        pname="CHD-1",
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data=[[(0, 0, 1), -qwel, caux[idx]]],
        auxiliary=tsp,
        pname="WEL-1",
    )

    if energy[idx]:
        tmodel, tdis, tic, tadv, tssm, toc = (
            flopy.mf6.ModflowGwe,
            flopy.mf6.ModflowGwedis,
            flopy.mf6.ModflowGweic,
            flopy.mf6.ModflowGweadv,
            flopy.mf6.ModflowGwessm,
            flopy.mf6.ModflowGweoc,
        )
        exgtype = "GWF6-GWE6"
    else:
        tmodel, tdis, tic, tadv, tssm, toc = (
            flopy.mf6.ModflowGwt,
            flopy.mf6.ModflowGwtdis,
            flopy.mf6.ModflowGwtic,
            flopy.mf6.ModflowGwtadv,
            flopy.mf6.ModflowGwtssm,
            flopy.mf6.ModflowGwtoc,
        )
        exgtype = "GWF6-GWT6"
    tm = tmodel(sim, modelname="tsp")
    imt = flopy.mf6.ModflowIms(sim, filename="tsp.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(imt, ["tsp"])
    tdis(tm, **dis)
    tic(tm, strt=cin[idx])
    tadv(tm, scheme="upstream")
    if energy[idx]:
        flopy.mf6.ModflowGweest(
            tm,
            porosity=porosity,
            density_water=rhow,
            heat_capacity_water=cpw,
            density_solid=rhos,
            heat_capacity_solid=cps,
        )
    else:
        flopy.mf6.ModflowGwtmst(tm, porosity=porosity)
    tssm(
        tm,
        sources=[
            ["CHD-1", "AUX", tsp],
            ["WEL-1", "AUXMIXED", tsp],
        ],
    )
    filerecord = "temperature_filerecord" if energy[idx] else "concentration_filerecord"
    toc(
        tm,
        **{filerecord: "tsp.ucn"},
        saverecord=[(tsp, "LAST")],
        printrecord=[("BUDGET", "LAST")],
    )
    if energy[idx]:
        flopy.mf6.ModflowGwfgwe(sim, exgtype=exgtype, exgmnamea="gwf", exgmnameb="tsp")
    else:
        flopy.mf6.ModflowGwfgwt(sim, exgtype=exgtype, exgmnamea="gwf", exgmnameb="tsp")
    return sim, None


def check_output(idx, test):
    ws = test.workspace
    tsp = "TEMPERATURE" if energy[idx] else "CONCENTRATION"
    conc = flopy.utils.HeadFile(ws / "tsp.ucn", text=tsp).get_data()
    # -- the well removes water at the lower of the two values, and the first
    #    cell stays at the inflow value
    cwel = min(caux[idx], cin[idx])
    vcell = delr * delc * (top - bot)
    if energy[idx]:
        # -- heat stored per degree, and heat carried per unit of water
        capacity = (porosity * rhow * cpw + (1.0 - porosity) * rhos * cps) * vcell
        carried = rhow * cpw
        budgetkey = "ENERGY BUDGET FOR ENTIRE MODEL"
    else:
        capacity = porosity * vcell
        carried = 1.0
        budgetkey = "MASS BUDGET FOR ENTIRE MODEL"
    expected = cin[idx] + qwel * carried * (cin[idx] - cwel) * perlen / capacity
    assert np.isclose(conc[0, 0, 0], cin[idx]), f"first cell {conc[0, 0, 0]}"
    assert np.isclose(conc[0, 0, 1], expected), (
        f"second cell {conc[0, 0, 1]}, expected {expected}"
    )
    budget = flopy.utils.Mf6ListBudget(ws / "tsp.lst", budgetkey=budgetkey)
    rates = budget.get_dataframes(start_datetime=None)[0].iloc[-1]
    # -- a well value below zero gives a negative outflow, reported as inflow
    removed = rates["WEL_OUT"] - rates["WEL_IN"]
    assert np.isclose(removed, qwel * carried * cwel), (
        f"well removes {removed}, expected {qwel * carried * cwel}"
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
