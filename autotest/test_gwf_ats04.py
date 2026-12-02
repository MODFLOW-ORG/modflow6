"""
An ATS period ends at the period length, even when a retry leaves less
than dtmin in the period.

1-day periods. In a and b the first step fails and is retried with the
step divided by dtfailadj, then a step shorter than dtmin ends the period.

  - a: dtmin 0.5, retry 0.667, then 0.333.
  - b: dtmin 0.2, retry 0.909, then 0.0909, over two periods.
  - c: two periods, first step 0.8 converges, no retry.
  - d: as b, but dt0 0 in period 2, which starts at dtmin.
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework
from test_gwf_ats03 import build_models

cases = ["gwf_ats04a", "gwf_ats04b", "gwf_ats04c", "gwf_ats04d"]
perlen = 1.0
dt0 = [[perlen], [perlen, perlen], [0.8, 0.8], [perlen, 0.0]]
dtmin = [0.5, 0.2, 0.2, 0.2]
dtmax = perlen
dtadj = 2.0
dtfailadj = [1.5, 1.1, 1.1, 1.1]
nper = [1, 2, 2, 2]
retried = [True, True, False, True]


def build(idx, test):
    sim, _ = build_models(0, test)
    sim.name = cases[idx]
    sim.tdis.nper.set_data(nper[idx])
    sim.tdis.perioddata.set_data([(perlen, 1, 1.0) for _ in range(nper[idx])])
    sim.tdis.ats.maxats.set_data(nper[idx])
    sim.tdis.ats.perioddata.set_data(
        [
            (kper, dt0[idx][kper], dtmin[idx], dtmax, dtadj, dtfailadj[idx])
            for kper in range(nper[idx])
        ]
    )
    gwf = sim.get_model()
    gwf.npf.save_flows.set_data(True)
    gwf.oc.saverecord.set_data({0: [("HEAD", "ALL"), ("BUDGET", "ALL")]})
    return sim, None


def check_output(idx, test):
    gwfname = "gwf_ats03a"

    fpth = os.path.join(test.workspace, "mfsim.lst")
    with open(fpth) as f:
        lst = f.read()
    if retried[idx]:
        assert "will be retried" in lst, "first time step was not retried"
    else:
        assert "will be retried" not in lst, "a time step was retried"

    fpth = os.path.join(test.workspace, gwfname + ".cbc")
    rec = flopy.utils.CellBudgetFile(fpth).recordarray
    rec = rec[rec["text"] == rec["text"][0]]  # one per step
    tol = 1e-12

    if retried[idx]:
        retry = perlen / dtfailadj[idx]
        expected = [retry, perlen - retry]
        assert np.allclose(rec["delt"][:2], expected, rtol=0.0, atol=tol), (
            f"first steps {rec['delt'][:2]} should be {expected}"
        )

    # with dt0 0, a period starts with the last step, raised to dtmin
    for kper in range(1, nper[idx]):
        if dt0[idx][kper] == 0.0:
            first = rec["delt"][rec["kper"] == kper + 1][0]
            assert np.isclose(first, dtmin[idx], rtol=0.0, atol=tol), (
                f"period {kper + 1} first step {first} should be {dtmin[idx]}"
            )

    # no time skipped
    assert np.allclose(rec["totim"], np.cumsum(rec["delt"]), rtol=0.0, atol=tol), (
        f"totim {rec['totim']} differs from the summed steps {np.cumsum(rec['delt'])}"
    )

    for kper in range(nper[idx]):
        r = rec[rec["kper"] == kper + 1]
        simulated = r["delt"].sum()
        pertim = r["pertim"][-1]
        totim = r["totim"][-1]
        msg = (
            f"period {kper + 1}: simulated time {simulated} and pertim {pertim} "
            f"should be {perlen}, totim {totim} should be {(kper + 1) * perlen}"
        )
        assert np.allclose(
            [simulated, pertim, totim],
            [perlen, perlen, (kper + 1) * perlen],
            rtol=0.0,
            atol=tol,
        ), msg


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
