"""
Test that the multi-aquifer well transport package uses the connection flows
of a partly screened well with the SCREEN_GEOMETRY option.

A well injects water of concentration 1 into two confined aquifers separated by
a confining unit. It is screened over all of the upper aquifer and the top 4 m
of the lower one, so the option reduces the flow to the lower aquifer. The
solute leaves the well at the well concentration, so the mass flow of each
connection is checked against the MAW connection flow times the well
concentration.

Cases:
  - mwt_screen : the injection well with the option, one 1-day time step.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["mwt_screen"]

# grid: an aquifer, a confining unit, and an aquifer; the well is in the
# center cell
nrow = ncol = 11
delr = 100.0
iwell = nrow // 2
top = 0.0
botm = [-20.0, -24.0, -44.0]
kh = [10.0, 1.0e-3, 10.0]
hbound = 10.0

# well properties: injection rate and concentration, and the screen in each
# aquifer layer
radius = 0.1
rate = 200.0
cinject = 1.0
screens = {0: (0.0, -20.0), 2: (-24.0, -28.0)}

# bounds of the checks: the largest ratio of the flow to the lower aquifer to
# the flow to the upper one, and the relative tolerance of the mass flows
flow_ratio_max = 0.5
mass_rtol = 1e-8


def build_models(idx, test):
    name = cases[idx]
    gwfname, gwtname = "gwf_" + name, "gwt_" + name
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim, perioddata=[(1.0, 1, 1.0)])

    gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname)
    imsgwf = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        rcloserecord=1e-8,
        linear_acceleration="bicgstab",
        filename=f"{gwfname}.ims",
    )
    sim.register_ims_package(imsgwf, [gwfname])
    nlay = len(botm)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hbound)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kh, k33=kh)
    chd = []
    for k in screens:
        for i in range(nrow):
            for j in range(ncol):
                if i in (0, nrow - 1) or j in (0, ncol - 1):
                    chd.append([(k, i, j), hbound, 0.0])
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=chd, auxiliary="CONCENTRATION", pname="CHD-1"
    )
    connectiondata = []
    for icon, k in enumerate(screens):
        scrn_top, scrn_bot = screens[k]
        connectiondata.append([0, icon, (k, iwell, iwell), scrn_top, scrn_bot, 0, 0])
    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        screen_geometry=True,
        packagedata=[[0, radius, botm[-1], hbound, "THIEM", len(screens)]],
        connectiondata=connectiondata,
        perioddata={0: [[0, "rate", rate]]},
        pname="MAW-1",
    )
    obs = []
    for icon in range(len(screens)):
        obs.append((f"q{icon + 1}", "maw", 1, icon + 1))
    maw.obs.initialize(continuous={(f"{gwfname}.maw.obs.bin", "binary"): obs})

    gwt = flopy.mf6.ModflowGwt(sim, modelname=gwtname)
    imsgwt = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-10,
        inner_dvclose=1e-11,
        rcloserecord=1e-8,
        linear_acceleration="bicgstab",
        filename=f"{gwtname}.ims",
    )
    sim.register_ims_package(imsgwt, [gwtname])
    flopy.mf6.ModflowGwtdis(
        gwt, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delr, top=top, botm=botm
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="UPSTREAM")
    mwt = flopy.mf6.ModflowGwtmwt(
        gwt,
        packagedata=[(0, 0.0)],
        mwtperioddata={0: [(0, "RATE", cinject)]},
        flow_package_name="MAW-1",
        pname="MAW-1",
    )
    obs = [("cwell", "concentration", 1)]
    for icon in range(len(screens)):
        obs.append((f"m{icon + 1}", "mwt", 1, icon + 1))
    mwt.obs.initialize(continuous={(f"{gwtname}.mwt.obs.bin", "binary"): obs})
    flopy.mf6.ModflowGwtssm(gwt, sources=[["CHD-1", "AUX", "CONCENTRATION"]])
    flopy.mf6.ModflowGwfgwt(
        sim, exgtype="GWF6-GWT6", exgmnamea=gwfname, exgmnameb=gwtname
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    ws = test.workspace
    maw = flopy.utils.Mf6Obs(ws / f"gwf_{name}.maw.obs.bin", isBinary=True)
    mwt = flopy.utils.Mf6Obs(ws / f"gwt_{name}.mwt.obs.bin", isBinary=True)
    qmaw = maw.get_data()
    qmwt = mwt.get_data()
    cwell = qmwt["CWELL"][-1]
    assert 0.0 < cwell < cinject, f"well concentration {cwell}"

    # without the option the aquifers, which have the same transmissivity,
    # would take about the same flow; with it the partly screened lower
    # aquifer takes much less, and each connection carries the well
    # concentration
    q1 = qmaw["Q1"][-1]
    q2 = qmaw["Q2"][-1]
    assert q1 < 0.0 and q2 < 0.0, f"MAW connection flows {q1}, {q2}"
    assert abs(q2) < flow_ratio_max * abs(q1), (
        f"MAW flow to the lower aquifer {q2}, upper {q1}"
    )
    for icon in range(len(screens)):
        q = qmaw[f"Q{icon + 1}"][-1]
        m = qmwt[f"M{icon + 1}"][-1]
        assert np.isclose(m, q * cwell, rtol=mass_rtol), (
            f"connection {icon + 1} mass flow {m}, expected {q * cwell}"
        )


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
