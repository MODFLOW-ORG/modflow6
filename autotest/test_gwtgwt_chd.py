"""
Test transport through a constant-head cell on a GWF-GWF exchange.

Model a has three columns with a CHD in the first. Model b has two
columns, with a CHD in the first, which is the exchange cell, and a
well injecting water in the second. Water flows from model a into
b's CHD cell, which also takes the well's water from its neighbor.

The CHD rate in model b's CHD cell includes the exchange flow, and
the concentration there is the flow-weighted mix of the exchange
and well water.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["gwtgwtchd"]
ncol = {"a": 3, "b": 2}
xorigin = {"a": 0.0, "b": 3.0}
chd = {"a": [[(0, 0, 0), 2.0, 1.0]], "b": [[(0, 0, 0), -1.0, 0.0]]}
qwel = 0.5
exgdata = [((0, 0, 2), (0, 0, 0), 1, 0.5, 0.5, 1.0)]


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(10.0, 10, 1.0)])

    ims = flopy.mf6.ModflowIms(
        sim, pname="ims", inner_dvclose=1e-10, outer_dvclose=1e-10
    )
    for m in "ab":
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{m}", save_flows=True)
        flopy.mf6.ModflowGwfdis(
            gwf, nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m]
        )
        flopy.mf6.ModflowGwfic(gwf)
        flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=chd[m], auxiliary=["CONCENTRATION"]
        )
        if m == "b":
            flopy.mf6.ModflowGwfwel(
                gwf,
                stress_period_data=[[(0, 0, 1), qwel, 0.0]],
                auxiliary=["CONCENTRATION"],
                pname="WEL_0",
            )
        flopy.mf6.ModflowGwfoc(
            gwf,
            budget_filerecord=f"gwf{m}.cbc",
            head_filerecord=f"gwf{m}.hds",
            saverecord=[("BUDGET", "ALL"), ("HEAD", "ALL")],
        )
    sim.register_ims_package(ims, ["gwfa", "gwfb"])
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        nexg=1,
        exgmnamea="gwfa",
        exgmnameb="gwfb",
        exchangedata=exgdata,
        filename=f"{name}.gwfgwf",
    )

    imst = flopy.mf6.ModflowIms(
        sim,
        pname="imst",
        linear_acceleration="bicgstab",
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        filename=f"{name}.gwt.ims",
    )
    for m in "ab":
        gwt = flopy.mf6.ModflowGwt(sim, modelname=f"gwt{m}")
        flopy.mf6.ModflowGwtdis(
            gwt, nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m]
        )
        flopy.mf6.ModflowGwtic(gwt, strt=0.0)
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)
        flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
        sources = [["CHD_0", "AUX", "CONCENTRATION"]]
        if m == "b":
            sources.append(["WEL_0", "AUX", "CONCENTRATION"])
        flopy.mf6.ModflowGwtssm(gwt, sources=sources)
        flopy.mf6.ModflowGwtoc(
            gwt,
            concentration_filerecord=f"gwt{m}.ucn",
            saverecord=[("CONCENTRATION", "ALL")],
        )
        flopy.mf6.ModflowGwfgwt(
            sim,
            exgtype="GWF6-GWT6",
            exgmnamea=f"gwf{m}",
            exgmnameb=f"gwt{m}",
            filename=f"{m}.gwfgwt",
        )
    sim.register_ims_package(imst, ["gwta", "gwtb"])
    flopy.mf6.ModflowGwtgwt(
        sim,
        exgtype="GWT6-GWT6",
        nexg=1,
        exgmnamea="gwta",
        exgmnameb="gwtb",
        gwfmodelname1="gwfa",
        gwfmodelname2="gwfb",
        dsp_xt3d_off=True,
        exchangedata=exgdata,
        filename=f"{name}.gwtgwt",
    )
    return sim


def check_output(idx, test):
    sim = test.sims[0]
    gwfb = sim.get_model("gwfb")
    gwtb = sim.get_model("gwtb")

    # exchange inflow to b's CHD cell, from model a's heads
    ha = sim.get_model("gwfa").output.head().get_data().flatten()
    qexg = ha[-1] - chd["b"][0][1]

    # the CHD cell discharges the exchange and well water
    q = gwfb.output.budget().get_data(text="CHD")[-1]["q"][0]
    assert np.isclose(q, -(qexg + qwel)), (q, qexg)

    # its concentration is the flow-weighted mix of the two
    conc = gwtb.output.concentration().get_data().flatten()[0]
    cmix = qexg * chd["a"][0][2] / (qexg + qwel)
    assert np.isclose(conc, cmix), (conc, cmix)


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
