"""
Test that a change in reach width or cross section does not create or remove
water with the STORAGE option, for the kinematic-wave routing and the TVD
scheme.

Three wide rectangular reaches, not connected to the aquifer, start at the
steady depth for a constant inflow, and the width doubles at the start of
period 2. The water in each reach at the end of a time step must equal the
water at the end of the previous step, with the area calculated with the width
of that step, plus the inflow less the outflow over the step, and the storage
term must report that change.

Cases:
  - sfr-kwid        : kinematic-wave routing.
  - sfr-kwid-retry  : as sfr-kwid, with a solution limited to one outer
                      iteration, so that ATS repeats the time steps after the
                      change with shorter lengths.
  - sfr-twid        : TVD scheme; fails without the area saved at the end of
                      the previous step.
  - sfr-twid-retry  : as sfr-twid, with repeated time steps.
  - sfr-ktab        : kinematic-wave routing; a cross-section table replaces
                      the rectangular channel in period 2 instead of the width
                      change. The reach volume at the end of the previous step
                      less the volume at the end of the step must equal the
                      water the storage term releases.
  - sfr-ttab        : as sfr-ktab, with the TVD scheme.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "sfr-kwid",
    "sfr-kwid-retry",
    "sfr-twid",
    "sfr-twid-retry",
    "sfr-ktab",
    "sfr-ttab",
]

nper = 2
nreach = 3
rlen = 1000.0
wid1, wid2 = 10.0, 20.0
slope = 1.0e-3
man = 0.03
inflow = 1.0
nstp, delt = 10, 100.0
rtp = 10.0
dvclose = 2.0e-3
# cross-section fractions of the width and heights
xs_table = [
    (0.0, 1.0),
    (0.25, 0.25),
    (0.4, 0.0),
    (0.6, 0.0),
    (0.75, 0.25),
    (1.0, 1.0),
]


def is_tvd(name):
    return name.startswith("sfr-t")


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    tdis = flopy.mf6.ModflowTdis(
        sim,
        time_units="seconds",
        nper=nper,
        perioddata=[(nstp * delt, nstp, 1.0)] * nper,
    )
    if name.endswith("retry"):
        # one outer iteration converges only if the reach stages change by
        # less than the closure, so the time steps after the change fail and
        # are repeated a quarter as long; a dtadj of one keeps the shorter
        # length instead of reducing it every step
        tdis.ats.initialize(
            maxats=nper,
            perioddata=[(kper, delt, 1.0, delt, 1.0, 4.0) for kper in range(nper)],
            filename=f"{name}.ats",
        )
        flopy.mf6.ModflowIms(
            sim, complexity="simple", outer_maximum=1, outer_dvclose=dvclose
        )
    else:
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
            (n, -1, -1, -1, rlen, wid1, slope, rtp, 1.0, 0.0, man, ncon, 1.0, 0)
        )
    connectiondata = [[0, -1], [1, 0, -2], [2, 1]]
    perioddata = {0: [(0, "inflow", inflow)]}
    if name.endswith("tab"):
        tab = f"{name}.sfr.tab"
        flopy.mf6.ModflowUtlsfrtab(
            gwf, nrow=len(xs_table), ncol=2, table=xs_table, filename=tab
        )
        perioddata[1] = [(n, "cross_section", tab) for n in range(nreach)]
    else:
        perioddata[1] = [(n, "width", wid2) for n in range(nreach)]
    d0 = area(inflow, wid1) / wid1
    # ATS_COURANT selects the TVD scheme
    ats_courant = 1.0 if is_tvd(name) else None
    sfr = flopy.mf6.ModflowGwfsfr(
        gwf,
        storage=True,
        ats_courant=ats_courant,
        initialstages=[(n, rtp + d0) for n in range(nreach)],
        unit_conversion=1.0,
        nreaches=nreach,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata=perioddata,
        budget_filerecord=f"{name}.sfr.cbc",
    )
    obs = []
    for n in range(nreach):
        obs += [
            (f"d{n}", "depth", (n,)),
            (f"ext{n}", "ext-inflow", (n,)),
            (f"us{n}", "upstream-flow", (n,)),
            (f"ds{n}", "downstream-flow", (n,)),
        ]
    sfr.obs.initialize(
        filename=f"{name}.sfr.obs", continuous={(f"{name}.bsv", "binary"): obs}
    )
    # package budget files are saved only with a model budget file
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord=f"{name}.cbc", saverecord=[("BUDGET", "ALL")]
    )
    return sim, None


def width(time):
    # width in effect for the time step ending at time
    return wid1 if time <= nstp * delt + 1e-6 else wid2


def area(q, w):
    # wide rectangular channel: q = w d^(5/3) sqrt(s) / n
    d = (q * man / (w * np.sqrt(slope))) ** 0.6
    return w * d


def check_output(idx, test):
    name = cases[idx]
    obs = flopy.utils.Mf6Obs(test.workspace / f"{name}.bsv", isBinary=True).get_data()
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.sfr.cbc")
    storage = np.array([rec["q"] for rec in cbc.get_data(text="STORAGE")])
    times = obs["totim"]
    assert storage.shape == (times.size, nreach)
    if name.endswith("retry"):
        listing = (test.workspace / "mfsim.lst").read_text()
        assert "Failed solution for step" in listing, "no time step was repeated"
    if name.endswith("tab"):
        check_volume(name, cbc, obs)
        return
    tvd = is_tvd(name)

    # the reaches start at the steady depth for the first width
    a0 = area(inflow, wid1)
    aold = np.full(nreach, a0)
    dold = np.full(nreach, a0)
    for k, t in enumerate(times):
        dt = t - (times[k - 1] if k > 0 else 0.0)
        w = width(t)
        for n in range(nreach):
            qus = obs[f"EXT{n}"][k] + obs[f"US{n}"][k]
            qds = -obs[f"DS{n}"][k]
            if tvd:
                # the water at the reach depth
                anew = w * obs[f"D{n}"][k]
                dnew = anew
                released = aold[n] - anew
                balance = (qds - qus) * dt / rlen
                assert np.isclose(released, balance, rtol=1e-6, atol=1e-6), (
                    f"reach {n + 1}, time {t}: water released {released} is not "
                    f"the outflow less the inflow {balance}"
                )
            else:
                # the water at both ends of the reach
                anew = area(qus, w)
                dnew = area(qds, w)
                released = 0.5 * ((aold[n] + dold[n]) - (anew + dnew))
            # water going into storage is negative in the SFR budget
            expected = released * rlen / dt
            assert np.isclose(storage[k, n], expected, rtol=1e-5, atol=1e-6), (
                f"reach {n + 1}, time {t}: storage {storage[k, n]} is not the "
                f"change in stored water {expected}"
            )
            aold[n], dold[n] = anew, dnew


def check_volume(name, cbc, obs):
    # the water in each reach is the VOLUME saved with the storage term
    rec = cbc.get_data(text="STORAGE")
    storage = np.array([r["q"] for r in rec])
    volume = np.array([r["VOLUME"] for r in rec])
    times = obs["totim"]
    for k in range(1, times.size):
        t = times[k]
        dt = t - times[k - 1]
        for n in range(nreach):
            released = volume[k - 1, n] - volume[k, n]
            assert np.isclose(storage[k, n] * dt, released, rtol=1e-10, atol=1e-6), (
                f"reach {n + 1}, time {t}: storage {storage[k, n] * dt} is not "
                f"the change in reach volume {released}"
            )
            qus = obs[f"EXT{n}"][k] + obs[f"US{n}"][k]
            qds = -obs[f"DS{n}"][k]
            balance = (qds - qus) * dt
            assert np.isclose(released, balance, rtol=1e-5, atol=1e-3), (
                f"reach {n + 1}, time {t}: water released {released} is not "
                f"the outflow less the inflow {balance}"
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
