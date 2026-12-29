"""
Test the PRP COORDINATE_CHECK_METHOD option when a release
point is moved through the API, between two releases.

Cases:
  eager: the point is moved outside its cell, but
         x and y are checked only at load, so the run finishes
  lazy:  x and y are checked at each release, so the second
         release is an error
  local: x and y are local to the cell, and the point is moved
         within it by a local distance, so the run finishes

An error in the shared library ends the process, so the
simulation runs in a child process.

The flow system is the one on the FloPy readme.
"""

from multiprocessing import get_context

import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from modflow_devtools.markers import requires_pkg
from prt_test_utils import FlopyReadmeCase, get_model_name

nstp = 3  # simulation ends at t=1
releasetimes = [0.0, 0.5]  # in the first and second time steps
timeout = 60  # seconds
cases = {
    "prtapieager": {"method": "eager", "error": False, "dx": 5.0},
    "prtapilazy": {"method": "lazy", "error": True, "dx": 5.0},
    "prtapilocal": {"method": "lazy", "error": False, "dx": 0.5},
}
local_pt = [0, 0, 1, 3, 0.25, 0.5, 0.5]  # cell spans x [3, 4], y [8, 9]


def build_models(test):
    local = "local" in test.name
    options = {"local_xy": True} if local else {}
    return FlopyReadmeCase.get_prt_sim(
        test.name,
        test.workspace,
        test.targets["libmf6"],
        nstp=nstp,
        releasetimes=releasetimes,
        releasepts=[local_pt] if local else FlopyReadmeCase.releasepts_prt[:1],
        coordinate_check_method=cases[test.name]["method"],
        **options,
    )


def run_model(exe, ws, prt_name, dx):
    from modflowapi import ModflowApi

    mf6 = ModflowApi(str(exe), working_directory=str(ws))
    mf6.initialize()
    mf6.update()

    # move the point after the first release
    x = mf6.get_value_ptr(mf6.get_var_address("RPTX", prt_name, "PRP1"))
    x[0] += dx

    while mf6.get_current_time() < mf6.get_end_time():
        mf6.update()
    mf6.finalize()


def api_func(exe, ws, name):
    prt_name = get_model_name(name, "prt").upper()
    proc = get_context("spawn").Process(
        target=run_model, args=(exe, ws, prt_name, cases[name]["dx"])
    )
    proc.start()
    proc.join(timeout)
    if proc.is_alive():
        proc.kill()
        raise TimeoutError(f"{name} still running after {timeout} seconds")
    return proc.exitcode == 0, (ws / "mfsim.stdout").read_text().splitlines()


def check_output(test):
    # errors are wrapped, so join lines
    stdout = " ".join(" ".join(test.buffs[0]).split())
    error = "release point (x=" in stdout and "is not in cell 1" in stdout
    assert error == cases[test.name]["error"], stdout

    if "local" in test.name:
        prt_name = get_model_name(test.name, "prt")
        pls = pd.read_csv(test.workspace / f"{prt_name}.trk.csv")
        rel = pls[pls.ireason == 0].sort_values("trelease")
        assert np.allclose(rel[["x", "y"]], [[3.25, 8.5], [3.75, 8.5]])


@requires_pkg("modflowapi")
@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=build_models,
        api_func=lambda exe, ws: api_func(exe, ws, name),
        check=check_output,
        compare=None,
        xfail=cases[name]["error"],
    )
    test.run()
