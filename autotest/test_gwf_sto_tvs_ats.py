"""
Tests storage with a TVS time series when ATS retries a time step after the
first of a stress period.

A row of five convertible cells, 100 m on each side, from 0 m to 10 m, has
constant heads of 6 m at its ends and a specific yield of 0.1. Period 1 is one
1-day time step and period 2 has four. In period 2 a TVS time series raises the
specific yield of the three middle cells linearly from 0.1 to 0.3, and the
constant head at the left end rises to 9 m from the third time step, which
fails with the outer iteration limit and is retried by ATS with shorter time
steps.

Cases:
  - sto-tvs-ats : the water held in the middle cells changes, in every time
                  step, by the water STO reports taken into storage; the
                  specific yield of a time step is the mean of the time series
                  over the step.
"""

import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["sto-tvs-ats"]
ncol = 5
area = 100.0 * 100.0
sy = 0.1
sy_ts = [(0.0, sy), (1.0, sy), (5.0, 0.3)]
# the left constant head, stepwise: a time step takes the value at its start
hleft_ts = [(0.0, 6.0), (2.5, 9.0), (5.0, 9.0)]
# fails the time step in which the left constant head rises
OUTER_MAXIMUM = 3


def sy_mean(t0, t1):
    """Mean of the linear specific-yield time series from t0 to t1."""
    tts, yts = zip(*sy_ts)
    t = np.unique(np.concatenate(([t0, t1], [x for x in tts if t0 < x < t1])))
    return np.trapezoid(np.interp(t, tts, yts), t) / (t1 - t0)


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    perioddata = [(1.0, 1, 1.0), (4.0, 4, 1.0)]
    tdis = flopy.mf6.ModflowTdis(sim, nper=2, perioddata=perioddata)
    # steps keep their length (dtadj of one); a failed step is halved
    tdis.ats.initialize(maxats=1, perioddata=[(1, 1.0, 1e-3, 1.0, 1.0, 2.0)])
    # only failed steps change the time step length
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        outer_maximum=OUTER_MAXIMUM,
        ats_outer_maximum_fraction=0.0,
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=10.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    sto = flopy.mf6.ModflowGwfsto(
        gwf, save_flows=True, iconvert=1, ss=0.0, sy=sy, transient={0: True}
    )
    sto.tvs.initialize(
        perioddata={1: [[(0, 0, j), "SY", "sy"] for j in range(1, ncol - 1)]}
    )
    sto.tvs.ts.initialize(
        filename=f"{name}.tvs.ts",
        timeseries=sy_ts,
        time_series_namerecord="sy",
        interpolation_methodrecord="linear",
    )
    chd = flopy.mf6.ModflowGwfchd(
        gwf,
        stress_period_data={
            0: [[(0, 0, 0), 6.0], [(0, 0, ncol - 1), 6.0]],
            1: [[(0, 0, 0), "hleft"], [(0, 0, ncol - 1), 6.0]],
        },
    )
    chd.ts.initialize(
        filename=f"{name}.chd.ts",
        timeseries=hleft_ts,
        time_series_namerecord="hleft",
        interpolation_methodrecord="stepwise",
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    text = (test.workspace / "mfsim.lst").read_text()
    failed = re.findall(r"Failed solution for step (\d+) and period 2", text)
    assert any(int(kstp) > 1 for kstp in failed), failed

    hds = flopy.utils.HeadFile(test.workspace / f"{name}.hds")
    steps = hds.get_kstpkper()
    h = hds.get_alldata()[:, 0, 0, :]
    times = np.concatenate(([0.0], hds.get_times()))
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")

    def held(i):
        """Water held in the middle cells at the end of time step i."""
        syi = sy if steps[i][1] == 0 else sy_mean(times[i], times[i + 1])
        return sum(syi * area * h[i, j] for j in range(1, ncol - 1))

    for i in range(1, len(steps)):
        sto = cbc.get_data(text="STO-SY", kstpkper=steps[i])[0]
        release = sto.sum() * (times[i + 1] - times[i])
        change = held(i) - held(i - 1)
        assert np.isclose(change, -release, rtol=1e-8, atol=1e-6), (
            steps[i],
            change,
            -release,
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
