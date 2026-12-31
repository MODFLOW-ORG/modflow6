"""
Test the clock and flows that an API client sees in backward tracking.

The simulation time is the time since tracking started, at the end of
the flow simulation, and stress periods and time steps are numbered in
the order they are solved. Flows have the flow model's signs.
"""

from pathlib import Path

import flopy
import numpy as np
from framework import TestFramework
from modflow_devtools.markers import requires_pkg
from prt_test_utils import get_model_name
from test_prt_backward_numbers import build_prt_sim, get_steps, periods
from test_prt_backward_time_steps import build_gwf_sim

name = "bkapi"
gwf_name = get_model_name(name, "gwf")
prt_name = get_model_name(name, "prt")


def build_models(test):
    gwf_ws = test.workspace / "gwf"
    prt_ws = test.workspace / "prt"
    libmf6 = test.targets["libmf6"]
    return (
        build_gwf_sim(name, gwf_ws, test.targets["mf6"], periods, True),
        build_prt_sim(name, gwf_ws, prt_ws, libmf6, {len(periods) - 1: [("LAST",)]}),
    )


def api_func(exe, model_ws):
    from modflowapi import ModflowApi

    model_ws = Path(model_ws)
    bud = flopy.utils.CellBudgetFile(
        model_ws.parent / "gwf" / f"{gwf_name}.bud", precision="double"
    )
    nper = len(periods)
    end_time = sum(perlen for perlen, *_ in periods)

    mf6 = ModflowApi(exe, working_directory=model_ws)
    mf6.initialize()
    assert mf6.get_start_time() == 0.0
    assert np.isclose(mf6.get_end_time(), end_time)

    def get(*args):
        return mf6.get_value(mf6.get_var_address(*args))

    nsteps = 0
    for (kper, kstp), (start, _) in get_steps().items():
        assert mf6.get_current_time() < mf6.get_end_time()
        mf6.update()
        nsteps += 1

        # the clock is at the time that the flow model's step started
        assert np.isclose(mf6.get_current_time(), end_time - start)
        assert get("KPER", "TDIS")[0] == nper - kper + 1
        assert get("KSTP", "TDIS")[0] == periods[kper - 1][1] - kstp + 1

        # flows are the flow model's for the same step
        flowja = bud.get_data(text="FLOW-JA-FACE", kstpkper=(kstp - 1, kper - 1))
        actual = get("GWFFLOWJA", prt_name.upper(), "FMI")
        assert np.abs(actual).max() > 0
        assert np.allclose(actual, flowja[0].flatten())

    assert nsteps == sum(nstp for _, nstp, _ in periods)
    assert np.isclose(mf6.get_current_time(), mf6.get_end_time())
    mf6.finalize()
    return True, (model_ws / "mfsim.stdout").read_text().splitlines()


@requires_pkg("modflowapi")
def test_mf6model(function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=build_models,
        api_func=api_func,
        compare=None,
    )
    test.run()
