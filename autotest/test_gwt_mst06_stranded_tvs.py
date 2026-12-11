"""
Tests that stranded mass keeps a uniform concentration uniform when the water
released to specific yield storage is not the specific yield times the change
in saturation.

A row of three cells, 10 m thick, starts half saturated at a concentration of
1 g/m3, with a constant head in the first cell. A well pumps the third cell
for 10 d, and the water table recovers for 10 d without rising above its
starting level. All water entering the cells has a concentration of 1 g/m3,
so the concentration stays 1 g/m3.

Cases:
  - drain : the specific yield is constant.
  - tvs   : the TVS Package doubles the specific yield of the middle cell when
            pumping starts, so the flow model takes up water at a falling
            water table; the water left behind in the drained part is held
            and returned at the concentration it had.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["drain", "tvs"]
porosity = 0.3
sy = 0.1
nper = 3


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(
        sim_name="tvs", sim_ws=test.workspace, exe_name=test.targets["mf6"]
    )
    flopy.mf6.ModflowTdis(
        sim, nper=nper, perioddata=[(1.0, 1, 1.0), (10.0, 10, 1.0), (10.0, 10, 1.0)]
    )

    def add_ims(fname):
        return flopy.mf6.ModflowIms(
            sim,
            complexity="moderate",
            outer_dvclose=1e-10,
            inner_dvclose=1e-12,
            linear_acceleration="bicgstab",
            filename=fname,
        )

    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="NEWTON")
    sim.register_ims_package(add_ims("gwf.ims"), ["gwf"])
    dis = {"nlay": 1, "nrow": 1, "ncol": 3, "delr": 10.0, "delc": 10.0}
    flopy.mf6.ModflowGwfdis(gwf, top=10.0, botm=0.0, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=5.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    sto = flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=0.0, sy=sy, transient={0: True})
    if name == "tvs":
        flopy.mf6.ModflowUtltvs(
            sto, perioddata={1: [[(0, 0, 1), "SY", 2.0 * sy]]}, filename="gwf.tvs"
        )
    flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={0: [[(0, 0, 0), 5.0, 1.0]]},
        auxiliary=["concentration"],
        pname="CHD-1",
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data={1: [[(0, 0, 2), -2.0, 1.0]], 2: []},
        auxiliary=["concentration"],
        pname="WEL-1",
    )

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    sim.register_ims_package(add_ims("gwt.ims"), ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, top=10.0, botm=0.0, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=1.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=porosity)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    flopy.mf6.ModflowGwtssm(
        gwt,
        sources=[
            ("CHD-1", "AUX", "CONCENTRATION"),
            ("WEL-1", "AUX", "CONCENTRATION"),
        ],
    )
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="gwt.ucn",
        saverecord=[("CONCENTRATION", "ALL")],
    )
    flopy.mf6.ModflowGwfgwt(sim, exgmnamea="gwf", exgmnameb="gwt")
    return sim


def check_output(idx, test):
    conc = flopy.utils.HeadFile(
        test.workspace / "gwt.ucn", text="CONCENTRATION", precision="double"
    ).get_alldata()
    err = np.abs(conc - 1.0).max()
    assert err < 1e-8, f"the concentration departs from 1 g/m3 by {err}"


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
