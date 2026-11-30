"""
An ATS step either ends the period or leaves at least dtmin.

In cases a to e, each 1-day period starts with a 1-day step that fails, and
dividing it by dtfailadj gives a retry that would leave less than dtmin.

Cases:
  - gwf_ats04a : dtmin = 0.5, the retry is shortened to 0.5 and the run
                 reaches the period end.
  - gwf_ats04b : dtmin = 0.6, no retry fits, so the simulation fails (xfail).
  - gwf_ats04c : dtmin = 0.2, the shortened retry ends at 0.8, which is not
                 exact in binary, and must not end the period.
  - gwf_ats04d : dtmin = 0.1, as gwf_ats04c with the retry ending at 0.9.
  - gwf_ats04e : as gwf_ats04c over two periods, so no time is skipped at the
                 end of either period.
  - gwf_ats04f : two periods, each starting with a 0.8-day step that
                 converges and ends at 0.8, which is not exact in binary, and
                 must not end the period.
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework
from test_gwf_ats03 import build_models

cases = [
    "gwf_ats04a",
    "gwf_ats04b",
    "gwf_ats04c",
    "gwf_ats04d",
    "gwf_ats04e",
    "gwf_ats04f",
]
perlen = 1.0
dt0 = [perlen, perlen, perlen, perlen, perlen, 0.8]
dtmin = [0.5, 0.6, 0.2, 0.1, 0.2, 0.2]
dtmax = perlen
dtadj = 2.0
dtfailadj = [1.5, 1.5, 1.1, 1.1, 1.1, 1.1]
nper = [1, 1, 1, 1, 2, 2]
retried = [True, False, True, True, True, False]
xfail = [False, True, False, False, False, False]


def build(idx, test):
    sim, _ = build_models(0, test)
    sim.name = cases[idx]
    sim.tdis.nper.set_data(nper[idx])
    sim.tdis.perioddata.set_data([(perlen, 1, 1.0) for _ in range(nper[idx])])
    sim.tdis.ats.maxats.set_data(nper[idx])
    sim.tdis.ats.perioddata.set_data(
        [
            (kper, dt0[idx], dtmin[idx], dtmax, dtadj, dtfailadj[idx])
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
    if xfail[idx]:
        assert "will be retried" not in lst, "first time step was retried"
        assert "convergence failure" in lst.lower(), "expected convergence failure"
        return
    if retried[idx]:
        assert "will be retried" in lst, "first time step was not retried"
    else:
        assert "will be retried" not in lst, "a time step was retried"

    fpth = os.path.join(test.workspace, gwfname + ".cbc")
    rec = flopy.utils.CellBudgetFile(fpth).recordarray
    rec = rec[rec["text"] == rec["text"][0]]  # one record per time step
    tol = 1e-12
    assert np.all(rec["delt"] >= dtmin[idx] - tol), f"step below dtmin: {rec['delt']}"

    # no time is skipped: totim is the running sum of the step lengths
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
        xfail=xfail[idx],
    )
    test.run()
