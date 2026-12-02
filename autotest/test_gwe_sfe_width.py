"""
Test that SFE streambed conduction follows a change in reach width.

Three rectangular reaches, each over an aquifer cell held at a constant
temperature, exchange no water with the aquifer; the width doubles at the
start of period 2. In every time step the streambed area of each reach must
equal the width times the length, and the streambed conduction must equal the
thermal conductance of that area times the temperature difference.

Cases:
  - sfe-kwid : kinematic-wave routing.
  - sfe-twid : TVD scheme.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["sfe-kwid", "sfe-twid"]

nper = 2
nreach = 3
rlen = 1000.0
wid1, wid2 = 10.0, 20.0
slope = 1.0e-3
man = 0.03
inflow = 1.0
nstp, delt = 10, 100.0
rtp = 10.0
d0 = 0.25
taq = 20.0
tstrm = 10.0
ktf = 1.0
rbthcnd = 0.1


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim,
        time_units="seconds",
        nper=nper,
        perioddata=[(nstp * delt, nstp, 1.0)] * nper,
    )

    # the aquifer has no stresses, so the head stays at its starting value
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    flopy.mf6.ModflowGwfdis(
        gwf,
        length_units="meters",
        nlay=1,
        nrow=1,
        ncol=nreach,
        delr=rlen,
        delc=rlen,
        top=100.0,
        botm=0.0,
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, transient={0: True})

    # <ifno> <cellid> <rlen> <rwid> <rgrd> <rtp> <rbth> <rhk> <man> <ncon>
    #        <ustrf> <ndv>
    packagedata = []
    for n in range(nreach):
        ncon = int(n > 0) + int(n < nreach - 1)
        packagedata.append(
            (n, 0, 0, n, rlen, wid1, slope, rtp, 1.0, 0.0, man, ncon, 1.0, 0)
        )
    connectiondata = [[0, -1], [1, 0, -2], [2, 1]]
    perioddata = {
        0: [(0, "inflow", inflow)],
        1: [(n, "width", wid2) for n in range(nreach)],
    }
    # ATS_COURANT selects the TVD scheme
    ats_courant = 1.0 if "-twid" in name else None
    flopy.mf6.ModflowGwfsfr(
        gwf,
        storage=True,
        ats_courant=ats_courant,
        initialstages=[(n, rtp + d0) for n in range(nreach)],
        unit_conversion=1.0,
        nreaches=nreach,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata=perioddata,
        budget_filerecord="gwf.sfr.cbc",
        pname="sfr",
    )
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")]
    )

    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims = flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab", filename="gwe.ims")
    sim.register_ims_package(ims, ["gwe"])
    flopy.mf6.ModflowGwedis(
        gwe,
        length_units="meters",
        nlay=1,
        nrow=1,
        ncol=nreach,
        delr=rlen,
        delc=rlen,
        top=100.0,
        botm=0.0,
    )
    flopy.mf6.ModflowGweest(
        gwe, porosity=0.3, heat_capacity_solid=800.0, density_solid=2650.0
    )
    flopy.mf6.ModflowGweic(gwe, strt=taq)
    flopy.mf6.ModflowGweadv(gwe, scheme="upstream")
    # SFR is a flow boundary; its energy is handled by SFE
    flopy.mf6.ModflowGwessm(gwe)
    flopy.mf6.ModflowGwectp(
        gwe, stress_period_data=[((0, 0, n), taq) for n in range(nreach)]
    )
    sfe = flopy.mf6.ModflowGwesfe(
        gwe,
        flow_package_name="sfr",
        packagedata=[(n, tstrm, ktf, rbthcnd) for n in range(nreach)],
        reachperioddata=[(0, "inflow", tstrm)],
        budget_filerecord="gwe.sfe.cbc",
    )
    obs = []
    for n in range(nreach):
        obs += [(f"t{n}", "temperature", (n,)), (f"c{n}", "strmbd-cond", (n,))]
    sfe.obs.initialize(
        filename="gwe.sfe.obs", digits=15, continuous={"gwe.sfe.csv": obs}
    )
    flopy.mf6.ModflowGweoc(
        gwe, budget_filerecord="gwe.cbc", saverecord=[("BUDGET", "ALL")]
    )
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    return sim, None


def width(time):
    # width in effect for the time step ending at time
    return wid1 if time <= nstp * delt + 1e-6 else wid2


def check_output(idx, test):
    ws = test.workspace
    sfr = flopy.utils.CellBudgetFile(ws / "gwf.sfr.cbc")
    obs = flopy.utils.Mf6Obs(ws / "gwe.sfe.csv").get_data()
    times = obs["totim"]
    area = np.array([r["FLOW-AREA"] for r in sfr.get_data(text="GWF")])
    assert area.shape == (times.size, nreach)

    for k, t in enumerate(times):
        w = width(t)
        for n in range(nreach):
            assert np.isclose(area[k, n], w * rlen), (
                f"reach {n + 1}, time {t}: streambed area {area[k, n]} is not "
                f"the width times the length {w * rlen}"
            )
            # conduction from the aquifer into the reach
            expected = ktf * area[k, n] / rbthcnd * (taq - obs[f"T{n}"][k])
            cond = obs[f"C{n}"][k]
            assert np.isclose(cond, expected, rtol=1e-10), (
                f"reach {n + 1}, time {t}: streambed conduction {cond} is not "
                f"{expected}"
            )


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
