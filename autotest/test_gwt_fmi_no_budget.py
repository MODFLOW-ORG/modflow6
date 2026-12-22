"""
A transport model reading flows from files must be given a GWF budget
file. An FMI Package without a GWFBUDGET entry is an input error.
"""

import os

import flopy
import numpy as np
import pytest
from flopy.utils.binaryfile import HeadFile
from framework import TestFramework

cases = ["fmi-nobud-hds", "fmi-nobud-nopd"]


def build_models(idx, test):
    name = cases[idx]
    nlay, nrow, ncol = 1, 1, 3
    top = 1.0
    ws = test.workspace

    sim = flopy.mf6.MFSimulation(sim_name=name, exe_name="mf6", sim_ws=ws)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname=name)
    ims = flopy.mf6.ModflowIms(sim)
    sim.register_ims_package(ims, [gwt.name])
    flopy.mf6.ModflowGwtdis(gwt, nlay=nlay, nrow=nrow, ncol=ncol, top=top, botm=[0.0])
    flopy.mf6.ModflowGwtic(gwt, strt=10.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.1)

    if "hds" in name:
        HeadFile.write(
            os.path.join(ws, "gwf.hds"),
            {(1, 1): top * np.ones((nrow, ncol))},
            precision="double",
        )
        flopy.mf6.ModflowGwtfmi(gwt, packagedata=[("GWFHEAD", "gwf.hds", None)])
    else:
        flopy.mf6.ModflowGwtfmi(gwt, flow_imbalance_correction=True)

    return sim, None


def check_output(idx, test):
    assert any("GWFBUDGET must be specified" in line for line in test.buffs[0])


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        xfail=True,
    )
    test.run()
