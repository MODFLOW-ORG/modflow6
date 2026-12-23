"""
Test the PRP COORDINATE_CHECK_METHOD option when a release
point is moved outside its cell through the API, between
two releases.

Cases:
  eager: x and y are checked only at load, so the run finishes
  lazy:  x and y are checked at each release, so the second
         release is an error

An error in the shared library ends the process, so the
simulation runs in a child process.

The flow system is the one on the FloPy readme.
"""

from multiprocessing import get_context

import pytest
from framework import TestFramework
from modflow_devtools.markers import requires_pkg
from prt_test_utils import FlopyReadmeCase, get_model_name

nstp = 3  # simulation ends at t=1
releasetimes = [0.0, 0.5]  # in the first and second time steps
timeout = 60  # seconds
cases = {
    "prtapieager": {"method": "eager", "error": False},
    "prtapilazy": {"method": "lazy", "error": True},
}


def build_models(test):
    return FlopyReadmeCase.get_prt_sim(
        test.name,
        test.workspace,
        test.targets["libmf6"],
        nstp=nstp,
        releasetimes=releasetimes,
        releasepts=FlopyReadmeCase.releasepts_prt[:1],
        coordinate_check_method=cases[test.name]["method"],
    )


def run_model(exe, ws, prt_name):
    from modflowapi import ModflowApi

    mf6 = ModflowApi(str(exe), working_directory=str(ws))
    mf6.initialize()
    mf6.update()

    # the first release is in the cell, move the point out of it
    x = mf6.get_value_ptr(mf6.get_var_address("RPTX", prt_name, "PRP1"))
    x[0] += 5.0

    while mf6.get_current_time() < mf6.get_end_time():
        mf6.update()
    mf6.finalize()


def api_func(exe, ws, name):
    prt_name = get_model_name(name, "prt").upper()
    proc = get_context("spawn").Process(target=run_model, args=(exe, ws, prt_name))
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
