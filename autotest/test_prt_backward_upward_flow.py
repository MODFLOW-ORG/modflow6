"""
Track particles up to the water table, carried by flow to a boundary package
in a dry cell above, then backward from where they end. Each should return to
where it was released, in the same travel time.

The flow model is that of the upward flow test, with evapotranspiration
assigned to dry cells above the water table.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework
from prt_test_utils import get_model_name
from test_prt_upward_flow import (
    TERM_BOUNDARY,
    TERMINATE,
    build_gwf_sim,
    build_prt_sim,
    get_cellid,
    ncol,
    perlen,
)

simname = "prtbkup"
cases = [f"{simname}_{c}" for c in ["dis", "disv", "tern", "face"]]

RELEASE = 0
TERM_TIMEOUT = 10


def load_track(ws, name):
    prt_name = get_model_name(name, "prt")
    return pd.read_csv(ws / f"{prt_name}.trk.csv")


def build_models(test):
    gwf_sim = build_gwf_sim(test.name, test.workspace / "gwf", test.targets["mf6"])
    prt_sim = build_prt_sim(test.name, test.workspace / "prt", test.targets["mf6"])
    return gwf_sim, prt_sim


def track_backward(test, ends):
    """Track backward from the given points, for the given travel times."""
    name = test.name
    ws = test.workspace / "bwd"
    sim = build_prt_sim(name, ws, test.targets["mf6"])
    sim.tdis.backward = True
    prt = sim.get_model()
    prt.remove_package("prp")
    # a package for each particle, as travel times differ
    for n, p in enumerate(ends.itertuples()):
        flopy.mf6.ModflowPrtprp(
            prt,
            pname=f"prp{n}",
            filename=f"{prt.name}.prp{n}",
            nreleasepts=1,
            packagedata=[
                (0, get_cellid(name, 2, int(p.icell - 1) % ncol), p.x, p.y, p.z)
            ],
            nreleasetimes=1,
            releasetimes=[(perlen,)],
            stoptraveltime=p.t,
            dev_forceternary="tern" in name,
            exit_solve_tolerance=1e-10,
        )
    sim.write_simulation(silent=True)
    success, buff = sim.run_simulation(silent=True, report=True)
    assert success, "\n".join(buff)
    return load_track(ws, name)


def check_output(test):
    fwd = load_track(test.workspace / "prt", test.name)
    starts = fwd[fwd.ireason == RELEASE].sort_values("irpt")
    ends = fwd[fwd.ireason == TERMINATE].sort_values("irpt")
    assert (ends.istatus == TERM_BOUNDARY).all()

    # leave out the particle released at the water table
    moved = ends.t.to_numpy() > 0.0
    assert moved.sum() == 3
    starts, ends = starts[moved], ends[moved]

    bwd = track_backward(test, ends)
    bwd = bwd[bwd.ireason == TERMINATE].sort_values("iprp")
    assert (bwd.istatus == TERM_TIMEOUT).all()
    assert np.allclose(perlen - bwd.t, ends.t)
    for c in ["x", "y", "z"]:
        assert np.allclose(bwd[c], starts[c], atol=1e-5), f"{c}\n{bwd}\n{starts}"


@pytest.mark.parametrize("name", cases)
def test_mf6model(name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=build_models,
        check=check_output,
        targets=targets,
        compare=None,
    )
    test.run()
