"""
XT3D dispersion checks of the model setup.

Cases:
  - dsp07a : one-layer unconfined row with a river that rises; XT3D matches
             XT3D_OFF because the model has no vertical connections (#3332).
  - dsp07b : 3 by 3 grid; a warning is written because the neighbors of
             neighbors of a cell include every cell of the model.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["dsp07a", "dsp07b"]
NPER = 130


def stage(day):
    if day <= 91:
        return 3.0
    f = min((day - 91) / 75.0, 1.0)
    return 3.0 + 1.2 * 0.5 * (1.0 - np.cos(np.pi * f))


def build_row(ws):
    ncol = 50
    sim = flopy.mf6.MFSimulation(sim_name=cases[0], sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=NPER, perioddata=[(1.0, 1, 1.0)] * NPER)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8)
    sim.register_ims_package(ims, ["gwf"])
    dis = {"nlay": 1, "nrow": 1, "ncol": ncol, "delr": 5.0, "delc": 1.0}
    dis.update(top=6.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=3.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=10.0)
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=1, ss=1e-5, sy=0.15, steady_state={0: True}, transient={1: True}
    )
    flopy.mf6.ModflowGwfriv(
        gwf,
        stress_period_data={
            k: [[(0, 0, 0), stage(k), 100.0, 2.0, 0.0]] for k in range(NPER)
        },
        auxiliary="CONCENTRATION",
        pname="RIVER",
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data={0: [[(0, 0, ncol - 1), 0.06, 0.0]]},
        auxiliary="CONCENTRATION",
        pname="UPLAND",
    )
    # -- the same transport model with and without XT3D
    for name, xt3d_off in (("gwt", False), ("gwtoff", True)):
        gwt = flopy.mf6.ModflowGwt(sim, modelname=name)
        imt = flopy.mf6.ModflowIms(
            sim,
            filename=f"{name}.ims",
            outer_dvclose=1e-8,
            outer_maximum=200,
            inner_maximum=300,
            linear_acceleration="bicgstab",
        )
        sim.register_ims_package(imt, [name])
        flopy.mf6.ModflowGwtdis(gwt, **dis)
        flopy.mf6.ModflowGwtic(gwt, strt=100.0)
        flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
        flopy.mf6.ModflowGwtdsp(gwt, xt3d_off=xt3d_off, alh=1.0, ath1=0.1)
        flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
        flopy.mf6.ModflowGwtssm(
            gwt,
            sources=[
                ["RIVER", "AUX", "CONCENTRATION"],
                ["UPLAND", "AUX", "CONCENTRATION"],
            ],
        )
        flopy.mf6.ModflowGwtoc(
            gwt,
            concentration_filerecord=f"{name}.ucn",
            saverecord=[("CONCENTRATION", "LAST")],
        )
        flopy.mf6.ModflowGwfgwt(
            sim,
            exgtype="GWF6-GWT6",
            exgmnamea="gwf",
            exgmnameb=name,
            filename=f"{name}.gwfgwt",
        )
    return sim


def build_small(ws):
    sim = flopy.mf6.MFSimulation(sim_name=cases[1], sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=3, ncol=3, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 2, 2), 0.0]]
    )
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imt = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab")
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=3, ncol=3, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtdsp(gwt, alh=1.0, ath1=0.1)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=[[(0, 0, 0), 1.0]])
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim


def build_models(idx, test):
    build = build_row if idx == 0 else build_small
    return build(test.workspace), None


def check_output(idx, test):
    ws = test.workspace
    if idx == 0:
        conc = [
            flopy.utils.HeadFile(ws / f"{name}.ucn", text="CONCENTRATION").get_data()
            for name in ("gwt", "gwtoff")
        ]
        assert np.allclose(conc[0], conc[1], atol=1e-8), (
            "XT3D and XT3D_OFF concentrations differ"
        )
    else:
        lst = " ".join((ws / "mfsim.lst").read_text().split())
        assert "include every cell of the model" in lst, "warning not written"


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
