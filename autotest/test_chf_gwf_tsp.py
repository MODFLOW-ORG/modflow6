"""
Test transport in an aquifer that loses water to a stream.

A one-cell GWF model is connected to a one-reach CHF model by an
exchange with fixed conductance. A well in the aquifer injects water
with a concentration (GWT) or temperature (GWE) of 1, and all of it
leaves through the exchange with the stream. There is no transport in
the stream.

The water leaving has the cell's concentration or temperature, so the
cell reaches 1 and stays there.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["chfgwf_gwt", "chfgwf_gwe"]
dis = {"nrow": 1, "ncol": 1, "top": -1.0, "botm": -2.0}


def build_models(idx, test):
    name = cases[idx]
    p = name[-3:]
    P = p.capitalize()
    aux = "CONCENTRATION" if p == "gwt" else "TEMPERATURE"
    dv = aux.lower()
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, perioddata=[(10.0, 10, 1.0)])
    solver = {
        "inner_dvclose": 1e-10,
        "outer_dvclose": 1e-10,
        "linear_acceleration": "bicgstab",
    }

    ims = flopy.mf6.ModflowIms(sim, pname="ims", **solver)
    chf = flopy.mf6.ModflowChf(sim, modelname="chf")
    flopy.mf6.ModflowChfdisv1D(
        chf,
        nodes=1,
        nvert=2,
        width=1.0,
        bottom=0.0,
        vertices=[[0, 0.0, 0.0], [1, 1.0, 0.0]],
        cell1d=[[0, 0.5, 2, 0, 1]],
    )
    flopy.mf6.ModflowChfdfw(chf, manningsn=0.035)
    flopy.mf6.ModflowChfic(chf, strt=1.0)
    flopy.mf6.ModflowChfchd(chf, stress_period_data=[(0, 1.0)])

    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data=[[(0, 0, 0), 1.0, 1.0]],
        auxiliary=[aux],
        pname="wel",
    )
    sim.register_ims_package(ims, ["chf", "gwf"])
    flopy.mf6.ModflowChfgwf(
        sim,
        exgtype="CHF6-GWF6",
        nexg=1,
        exgmnamea="chf",
        exgmnameb="gwf",
        fixed_conductance=True,
        exchangedata=[((0,), (0, 0, 0), 1.0, 1.0)],
    )

    imst = flopy.mf6.ModflowIms(sim, pname="imst", filename="t.ims", **solver)
    tsp = getattr(flopy.mf6, f"Modflow{P}")(sim, modelname=p)

    def package(ftype, **kwargs):
        getattr(flopy.mf6, f"Modflow{P}{ftype}")(tsp, **kwargs)

    package("dis", **dis)
    package("ic", strt=0.0)
    package("adv", scheme="upstream")
    if p == "gwt":
        package("mst", porosity=0.1)
    else:
        package(
            "est",
            porosity=0.1,
            heat_capacity_water=2.0,
            density_water=3.0,
            heat_capacity_solid=0.0,
            density_solid=1.0,
        )
    package("ssm", sources=[["wel", "AUX", aux]])
    package("oc", saverecord=[(dv, "LAST")], **{f"{dv}_filerecord": "tsp.ucn"})
    sim.register_ims_package(imst, [p])
    flopy.mf6.ModflowGwfgwt(
        sim, exgtype=f"GWF6-{p.upper()}6", exgmnamea="gwf", exgmnameb=p
    )
    return sim


def check_output(idx, test):
    text = "CONCENTRATION" if cases[idx].endswith("gwt") else "TEMPERATURE"
    ucn = flopy.utils.HeadFile(test.workspace / "tsp.ucn", text=text)
    cell = ucn.get_data().ravel()[0]
    assert np.isclose(cell, 1.0, atol=1e-6), cell


@pytest.mark.developmode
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
