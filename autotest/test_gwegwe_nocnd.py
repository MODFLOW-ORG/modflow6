"""
Advection of heat across a GWE-GWE exchange between models without CND.

Two one-row GWF models, a (3 columns) and b (2 columns), joined by a
GWF-GWF exchange. Water flows from a to b. The inflow at a's CHD has
temperature 1 and the initial temperature is 0. After 100 days every
cell in both models is at the inflow temperature.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["gwegwe-nocnd"]
ncol = {"a": 3, "b": 2}
xorigin = {"a": 0.0, "b": 3.0}
chd = {"a": [[(0, 0, 0), 2.0, 1.0]], "b": [[(0, 0, 1), -1.0, 0.0]]}
exgdata = [((0, 0, 2), (0, 0, 0), 1, 0.5, 0.5, 1.0)]


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(
        sim_name=cases[idx], exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(100.0, 10, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, pname="ims", inner_dvclose=1e-10)
    for m in "ab":
        dis = dict(nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m])
        gwf = flopy.mf6.ModflowGwf(sim, modelname=f"gwf{m}")
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        flopy.mf6.ModflowGwfic(gwf)
        flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
        flopy.mf6.ModflowGwfchd(
            gwf, stress_period_data=chd[m], auxiliary=["TEMPERATURE"]
        )
        flopy.mf6.ModflowGwfoc(gwf)
    sim.register_ims_package(ims, ["gwfa", "gwfb"])
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgtype="GWF6-GWF6",
        nexg=1,
        exgmnamea="gwfa",
        exgmnameb="gwfb",
        exchangedata=exgdata,
    )
    imse = flopy.mf6.ModflowIms(
        sim, pname="imse", linear_acceleration="bicgstab", filename="gwe.ims"
    )
    for m in "ab":
        dis = dict(nrow=1, ncol=ncol[m], top=1.0, botm=0.0, xorigin=xorigin[m])
        gwe = flopy.mf6.ModflowGwe(sim, modelname=f"gwe{m}")
        flopy.mf6.ModflowGwedis(gwe, **dis)
        flopy.mf6.ModflowGweic(gwe, strt=0.0)
        flopy.mf6.ModflowGweest(
            gwe,
            porosity=0.1,
            heat_capacity_water=4184.0,
            density_water=1000.0,
            heat_capacity_solid=840.0,
            density_solid=2650.0,
        )
        flopy.mf6.ModflowGweadv(gwe, scheme="upstream")
        flopy.mf6.ModflowGwessm(gwe, sources=[["CHD_0", "AUX", "TEMPERATURE"]])
        flopy.mf6.ModflowGweoc(
            gwe,
            temperature_filerecord=f"gwe{m}.ucn",
            saverecord=[("TEMPERATURE", "LAST")],
        )
        flopy.mf6.ModflowGwfgwe(
            sim,
            exgtype="GWF6-GWE6",
            exgmnamea=f"gwf{m}",
            exgmnameb=f"gwe{m}",
            filename=f"{m}.gwfgwe",
        )
    sim.register_ims_package(imse, ["gwea", "gweb"])
    flopy.mf6.ModflowGwegwe(
        sim,
        exgtype="GWE6-GWE6",
        nexg=1,
        exgmnamea="gwea",
        exgmnameb="gweb",
        gwfmodelname1="gwfa",
        gwfmodelname2="gwfb",
        adv_scheme="upstream",
        cnd_xt3d_off=True,
        exchangedata=exgdata,
    )
    return sim, None


def check_output(idx, test):
    for m in "ab":
        gwe = test.sims[0].get_model(f"gwe{m}")
        temp = gwe.output.temperature().get_data().ravel()
        assert np.allclose(temp, 1.0), f"gwe{m} temperatures {temp}"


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
