"""
Tests that CSUB starts a time step retried by ATS from the state at the end of
the previous time step.

A row of five confined cells, 100 m on each side and 20 m thick, has no-delay
interbeds and coarse-grained compressibility, with material properties updated.
A constant head of -2 m holds the left end, and a well at the right end pumps
60 m3/d from period 2. Run A uses ATS with an outer iteration limit that fails
some time steps, which are retried with shorter time steps. Run B has the time
steps run A took, as stress periods with no ATS and no retries.

Cases:
  - csub-ats-retry : the heads, total, inelastic, and elastic compaction,
                     thickness, porosity, and preconsolidation stress of runs
                     A and B are the same in every time step.
"""

import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["csub-ats-retry"]
ncol = 5
q = -60.0
# fails time steps of period 2, which ATS retries
OUTER_MAXIMUM = 3
perioddata_a = [(1.0, 1, 1.0), (0.5, 1, 1.0), (0.5, 1, 1.0)]
csub_obs = [
    "compaction-cell",
    "inelastic-compaction-cell",
    "elastic-compaction-cell",
    "thickness-cell",
    "theta-cell",
    "preconstress-cell",
]


def build_sim(ws, exe, perioddata, wel_from, ats):
    sim = flopy.mf6.MFSimulation(sim_name="csub", sim_ws=ws, exe_name=exe)
    tdis = flopy.mf6.ModflowTdis(sim, nper=len(perioddata), perioddata=perioddata)
    outer = 200
    if ats:
        # steps keep their length (dtadj of one); a failed step is halved
        tdis.ats.initialize(
            maxats=len(perioddata),
            perioddata=[
                (k, perlen / nstp, 1e-4, 10.0, 1.0, 2.0)
                for k, (perlen, nstp, _) in enumerate(perioddata)
            ],
        )
        outer = OUTER_MAXIMUM
    # only failed steps change the time step length
    flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-9,
        outer_maximum=outer,
        ats_outer_maximum_fraction=0.0,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="csub", newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=0.0, botm=-20.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=-2.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=0.0, sy=0.0, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), -2.0]])
    wel = {k: [[(0, 0, ncol - 1), q]] for k in range(wel_from, len(perioddata))}
    wel[0] = []
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel)
    csub = flopy.mf6.ModflowGwfcsub(
        gwf,
        ninterbeds=ncol,
        cg_ske_cr=1e-5,
        cg_theta=0.3,
        packagedata=[
            [j, (0, 0, j), "nodelay", -2.0, 0.5, 1.0, 5e-3, 1e-4, 0.3, 999.0, -999.0]
            for j in range(ncol)
        ],
        beta=0.0,
        head_based=True,
        update_material_properties=True,
    )
    cells = [(0, 0, j) for j in range(ncol)]
    csub.obs.initialize(
        continuous={
            ("csub.obs.bin", "binary"): [
                (f"{t}{j}", t, cell) for t in csub_obs for j, cell in enumerate(cells)
            ]
        }
    )
    obs = flopy.mf6.ModflowUtlobs(
        gwf,
        continuous={
            ("head.obs.bin", "binary"): [
                (f"h{j}", "head", cell) for j, cell in enumerate(cells)
            ]
        },
    )
    return sim


def build_models(idx, test):
    return build_sim(test.workspace, "mf6", perioddata_a, 1, True), None


def step_periods(times, kpers):
    """Stress periods for the time steps of run A, one per run of equal steps."""
    dts = np.diff(np.concatenate(([0.0], times)))
    perioddata = []
    wel_from = None
    last_kper, last_dt = None, None
    for dt, kper in zip(dts, kpers):
        if perioddata and kper == last_kper and np.isclose(dt, last_dt, rtol=1e-12):
            perlen, nstp, _ = perioddata[-1]
            perioddata[-1] = (perlen + dt, nstp + 1, 1.0)
        else:
            if kper == 1 and wel_from is None:
                wel_from = len(perioddata)
            perioddata.append((dt, 1, 1.0))
        last_kper, last_dt = kper, dt
    return perioddata, wel_from


def check_output(idx, test):
    text = (test.workspace / "mfsim.lst").read_text()
    assert re.search(r"Failed solution for step \d+ and period 2", text)

    def read_obs(ws):
        heads = flopy.utils.Mf6Obs(ws / "head.obs.bin", isBinary=True)
        csub = flopy.utils.Mf6Obs(ws / "csub.obs.bin", isBinary=True)
        return heads.get_data(), csub.get_data()

    heads_a, csub_a = read_obs(test.workspace)
    times = heads_a["totim"]
    period_ends = np.cumsum([perlen for perlen, _, _ in perioddata_a])
    kpers = np.searchsorted(period_ends, times - 1e-9)
    perioddata, wel_from = step_periods(times, kpers)

    ws_b = test.workspace / "b"
    sim = build_sim(ws_b, test.targets["mf6"], perioddata, wel_from, False)
    sim.write_simulation(silent=True)
    success, _ = sim.run_simulation(silent=True)
    assert success
    assert "Failed solution" not in (ws_b / "mfsim.lst").read_text()

    heads_b, csub_b = read_obs(ws_b)
    assert np.allclose(heads_b["totim"], times, rtol=1e-10)
    for j in range(ncol):
        dh = np.abs(heads_a[f"H{j}"] - heads_b[f"H{j}"]).max()
        assert dh < 1e-4, (j, dh)
        for t in csub_obs:
            name = f"{t}{j}".upper()
            diff = np.abs(csub_a[name] - csub_b[name]).max()
            assert diff < 1e-7, (name, diff)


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
