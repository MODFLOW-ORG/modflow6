"""
This test reuses the simulation data and config in
test_gwt_gwtgwt_drycell.py and runs it in parallel mode, with the right flow
and transport models on a second process.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["par_drycell_tvd", "par_drycell_tvd_nr"]


def build_models(idx, test):
    from test_gwt_gwtgwt_drycell import build_models as build

    sim, dummy = build(idx, test)
    partitions = [
        ("gwf", 0),
        ("gwt", 0),
        ("gwfl", 0),
        ("gwtl", 0),
        ("gwfr", 1),
        ("gwtr", 1),
    ]
    flopy.mf6.ModflowUtlhpc(sim, partitions=partitions)
    return sim, dummy


def check_output(idx, test):
    from test_gwt_gwtgwt_drycell import check_output as check

    check(idx, test)


@pytest.mark.parallel
@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        parallel=True,
        ncpus=2,
    )
    test.run()
