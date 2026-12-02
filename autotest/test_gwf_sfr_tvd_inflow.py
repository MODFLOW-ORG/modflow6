"""
Test that the TVD flux limiter of the SFR kinematic-wave routing uses the
reach inflows of the previous time step.

Three wide rectangular reaches in series, not connected to the aquifer, start
at the steady depth for the first inflow; the inflow to the first reach then
rises and falls, one value per stress period. The downstream flow of each reach
in every time step must equal the limited outflow calculated from the stage and
the upstream inflows at the end of the previous step.

Cases:
  - sfr-tvd-inflow : Courant numbers well below one, so the limiter correction
                     is a large part of the outflow change.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["sfr-tvd-inflow"]

nreach = 3
rlen = 1000.0
rwid = 10.0
slope = 1.0e-3
man = 0.03
rtp = 10.0
delt = 100.0
inflows = [1.0, 2.0, 4.0, 6.0, 4.0, 2.0, 1.0, 1.0, 1.0, 1.0]
# the reach flow is perturbed by this much to calculate the celerity
deps = 0.999 * 1.0e-5


def build_models(idx, test):
    name = cases[idx]
    nper = len(inflows)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim, time_units="seconds", nper=nper, perioddata=[(delt, 1, 1.0)] * nper
    )
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, length_units="meters", nlay=1, nrow=1, ncol=1, top=100.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 50.0)])

    # <ifno> <cellid> <rlen> <rwid> <rgrd> <rtp> <rbth> <rhk> <man> <ncon>
    #        <ustrf> <ndv>
    packagedata = []
    for n in range(nreach):
        ncon = int(n > 0) + int(n < nreach - 1)
        packagedata.append(
            (n, -1, -1, -1, rlen, rwid, slope, rtp, 1.0, 0.0, man, ncon, 1.0, 0)
        )
    connectiondata = [[0, -1], [1, 0, -2], [2, 1]]
    perioddata = {kper: [(0, "inflow", q)] for kper, q in enumerate(inflows)}
    d0 = depth(inflows[0])
    # ATS_COURANT selects the TVD scheme; without ATS the step is not adapted
    sfr = flopy.mf6.ModflowGwfsfr(
        gwf,
        storage=True,
        ats_courant=1.0,
        initialstages=[(n, rtp + d0) for n in range(nreach)],
        unit_conversion=1.0,
        nreaches=nreach,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata=perioddata,
    )
    obs = []
    for n in range(nreach):
        obs += [
            (f"stage{n}", "stage", (n,)),
            (f"ext{n}", "ext-inflow", (n,)),
            (f"us{n}", "upstream-flow", (n,)),
            (f"ds{n}", "downstream-flow", (n,)),
        ]
    sfr.obs.initialize(
        filename=f"{name}.sfr.obs", digits=15, continuous={f"{name}.csv": obs}
    )
    return sim, None


def manning(d):
    # wide rectangular channel with the wetted perimeter equal to the width
    return rwid * d ** (5.0 / 3.0) * np.sqrt(slope) / man


def depth(q):
    return (q * man / (rwid * np.sqrt(slope))) ** 0.6


def celerity(q):
    # flow perturbation divided by the change in area, as in the model
    return deps / (rwid * (depth(q + deps) - depth(q)))


def check_output(idx, test):
    name = cases[idx]
    obs = flopy.utils.Mf6Obs(test.workspace / f"{name}.csv").get_data()
    assert obs.size == len(inflows)

    # the reaches start at the steady depth, so every flow is the first inflow
    stage_old = np.full(nreach, rtp + depth(inflows[0]))
    qin_old = np.full(nreach, inflows[0])
    corrected = False
    for k in range(obs.size):
        qin = np.array([obs[f"EXT{n}"][k] + obs[f"US{n}"][k] for n in range(nreach)])
        for n in range(nreach):
            qout_old = manning(stage_old[n] - rtp)
            expected = qout_old
            courant = celerity(qout_old) * delt / rlen
            assert courant < 1.0, f"Courant number {courant} is not below one"
            dq = qout_old - qin_old[n]
            if n > 0 and abs(dq) > 1.0e-30:
                # van Leer limiter on the ratio of the flow changes across the
                # upstream reach and this reach
                r = (qin_old[n] - qin_old[n - 1]) / dq
                phi = (r + abs(r)) / (1.0 + abs(r))
                expected += 0.5 * (1.0 - courant) * phi * dq
                corrected = corrected or phi > 0.0
            qds = -obs[f"DS{n}"][k]
            assert np.isclose(qds, expected, rtol=1e-6, atol=1e-9), (
                f"reach {n + 1}, step {k + 1}: downstream flow {qds} is not "
                f"the limited outflow {expected}"
            )
        stage_old = np.array([obs[f"STAGE{n}"][k] for n in range(nreach)])
        qin_old = qin
    assert corrected, "the limiter never corrected the outflow"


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
