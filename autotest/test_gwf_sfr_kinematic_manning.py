"""
Test the reach storage term of the kinematic-wave STORAGE option, and that a
change in Manning's roughness does not create or remove water.

Three wide rectangular reaches, not connected to the aquifer, start at the
steady depth for a constant inflow. The storage term of each reach in every
time step must equal the water released, from the areas at both ends of the
reach, with the areas at the end of the previous step calculated with the
roughness of that step.

Cases:
  - sfr-kman    : the roughness doubles at the start of period 2.
  - sfr-kman-ts : the roughness follows a time series that changes every step.
  - sfr-kman-retry : as sfr-kman, with a solution limited to one outer
                     iteration, so that ATS repeats the long time steps after
                     the change with shorter lengths; each repeated step must
                     start from the previous accepted step.
  - sfr-kman-ss : as sfr-kman, with a steady-state period 1 and reaches that
                  start above the steady depth; the first transient step must
                  start from the steady-state solution.
  - sfr-kman-inact : as sfr-kman, with the last reach inactive in period 2 and
                     active again in period 3; it must restart empty.
  - sfr-kman-nr : as sfr-kman, with Newton-Raphson and reaches gaining water
                  from the aquifer; the storage term must be the one for the
                  solved head.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "sfr-kman",
    "sfr-kman-ts",
    "sfr-kman-retry",
    "sfr-kman-ss",
    "sfr-kman-inact",
    "sfr-kman-nr",
]

nreach = 3
rlen = 1000.0
rwid = 10.0
slope = 1.0e-3
man1, man2 = 0.03, 0.06
inflow = 1.0
nstp, delt = 10, 100.0
rtp = 10.0
dvclose = 2.0e-3
rhk = 1.0e-3


def number_of_periods(name):
    return 3 if name.endswith("inact") else 2


def build_models(idx, test):
    name = cases[idx]
    nper = number_of_periods(name)
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    tdis = flopy.mf6.ModflowTdis(
        sim,
        time_units="seconds",
        nper=nper,
        perioddata=[(nstp * delt, nstp, 1.0)] * nper,
    )
    if name.endswith("retry"):
        # one outer iteration converges only if the reach stages change by
        # less than the closure, so the long time steps after the change fail
        # and are repeated a quarter as long; a dtadj of one keeps the
        # shorter length instead of reducing it every step
        tdis.ats.initialize(
            maxats=nper,
            perioddata=[(kper, delt, 1.0, delt, 1.0, 4.0) for kper in range(nper)],
            filename=f"{name}.ats",
        )
        flopy.mf6.ModflowIms(
            sim, complexity="simple", outer_maximum=1, outer_dvclose=dvclose
        )
    elif name.endswith("-nr"):
        flopy.mf6.ModflowIms(sim, linear_acceleration="bicgstab")
    else:
        flopy.mf6.ModflowIms(sim)
    newton = "NEWTON" if name.endswith("-nr") else None
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, newtonoptions=newton)
    flopy.mf6.ModflowGwfdis(
        gwf, length_units="meters", nlay=1, nrow=1, ncol=1, top=100.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0)
    # the aquifer head is just above the streambed for the Newton case, so
    # the reaches gain water through a large conductance
    haq = 10.3 if name.endswith("-nr") else 50.0
    flopy.mf6.ModflowGwfic(gwf, strt=haq)
    if name.endswith("-ss"):
        flopy.mf6.ModflowGwfsto(
            gwf, iconvert=0, steady_state={0: True}, transient={1: True}
        )
    else:
        flopy.mf6.ModflowGwfsto(gwf, iconvert=0, transient={0: True})
    if name.endswith("-nr"):
        # the reaches exchange no water with a constant-head cell
        flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[((0, 0, 0), haq, 1.0e3)])
    else:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), haq)])

    # <ifno> <cellid> <rlen> <rwid> <rgrd> <rtp> <rbth> <rhk> <man> <ncon>
    #        <ustrf> <ndv>
    if name.endswith("-nr"):
        cellid, k = (0, 0, 0), rhk
    else:
        cellid, k = (-1, -1, -1), 0.0
    packagedata = [
        (n, *cellid, rlen, rwid, slope, rtp, 1.0, k, man1, 0, 1.0, 0)
        for n in range(nreach)
    ]
    for n in range(nreach):
        ncon = int(n > 0) + int(n < nreach - 1)
        packagedata[n] = packagedata[n][:11] + (ncon,) + packagedata[n][12:]
    connectiondata = [[0, -1], [1, 0, -2], [2, 1]]
    perioddata = {0: [(0, "inflow", inflow)]}
    if name.endswith("-ts"):
        perioddata[1] = [(n, "manning", "man") for n in range(nreach)]
    else:
        perioddata[1] = [(n, "manning", man2) for n in range(nreach)]
    if name.endswith("inact"):
        perioddata[1].append((nreach - 1, "status", "inactive"))
        perioddata[2] = [(nreach - 1, "status", "active")]
    d0 = area(inflow, man1) / rwid
    if name.endswith("-ss"):
        # the steady-state period removes the excess water
        d0 *= 2.0
    sfr = flopy.mf6.ModflowGwfsfr(
        gwf,
        storage=True,
        initialstages=[(n, rtp + d0) for n in range(nreach)],
        unit_conversion=1.0,
        nreaches=nreach,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata=perioddata,
        budget_filerecord=f"{name}.sfr.cbc",
    )
    if name.endswith("-ts"):
        sfr.ts.initialize(
            filename=f"{name}.sfr.ts",
            timeseries=[(0.0, man1), (nstp * delt, man1), (2 * nstp * delt, man2)],
            time_series_namerecord="man",
            interpolation_methodrecord="linear",
        )
    obs = []
    for n in range(nreach):
        obs += [
            (f"ext{n}", "ext-inflow", (n,)),
            (f"us{n}", "upstream-flow", (n,)),
            (f"ds{n}", "downstream-flow", (n,)),
        ]
    sfr.obs.initialize(filename=f"{name}.sfr.obs", continuous={f"{name}.csv": obs})
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord=f"{name}.cbc", saverecord=[("BUDGET", "ALL")]
    )
    return sim, None


def roughness(idx, time, dt):
    # roughness in effect for the time step ending at time; a time series value
    # is the average over the time step, the midpoint value for linear change
    if cases[idx].endswith("-ts"):
        tmid = time - 0.5 * dt
        return float(np.interp(tmid, [nstp * delt, 2 * nstp * delt], [man1, man2]))
    return man1 if time <= nstp * delt + 1e-6 else man2


def inactive(name, n, time):
    # the last reach of the inact case is inactive in period 2
    in_period2 = nstp * delt + 1e-6 < time <= 2 * nstp * delt + 1e-6
    return name.endswith("inact") and n == nreach - 1 and in_period2


def area(q, man):
    # wide rectangular channel: q = w d^(5/3) sqrt(s) / n
    d = (q * man / (rwid * np.sqrt(slope))) ** 0.6
    return rwid * d


def check_output(idx, test):
    name = cases[idx]
    obs = flopy.utils.Mf6Obs(test.workspace / f"{name}.csv").get_data()
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.sfr.cbc")
    storage = np.array([rec["q"] for rec in cbc.get_data(text="STORAGE")])
    times = obs["totim"]
    assert storage.shape == (times.size, nreach)
    if name.endswith("retry"):
        listing = (test.workspace / "mfsim.lst").read_text()
        assert "Failed solution for step" in listing, "no time step was repeated"

    # the reaches start at, or period 1 solves for, the steady depth
    aold = np.full(nreach, area(inflow, man1))
    dold = np.full(nreach, area(inflow, man1))
    for k, t in enumerate(times):
        dt = t - (times[k - 1] if k > 0 else 0.0)
        man = roughness(idx, t, dt)
        for n in range(nreach):
            qus = obs[f"EXT{n}"][k] + obs[f"US{n}"][k]
            qds = -obs[f"DS{n}"][k]
            aus = area(qus, man)
            ads = area(qds, man)
            if inactive(name, n, t):
                # an inactive reach is empty and reports no storage
                assert storage[k, n] == 0.0, f"reach {n + 1}, time {t}"
                aold[n], dold[n] = 0.0, 0.0
                continue
            if ads > 0.0:
                courant = 5.0 / 3.0 * qds / ads * dt / rlen
                assert courant < 1.0, f"Courant number {courant} is not below one"
            # water going into storage is negative in the SFR budget
            expected = -0.5 * ((aus + ads) - (aold[n] + dold[n])) * rlen / dt
            assert np.isclose(storage[k, n], expected, rtol=1e-5, atol=1e-6), (
                f"reach {n + 1}, time {t}: storage {storage[k, n]} is not the "
                f"change in stored water {expected}"
            )
            aold[n], dold[n] = aus, ads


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
