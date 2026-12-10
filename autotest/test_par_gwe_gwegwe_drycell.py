"""
This test reuses the simulation data and config in
test_gwe_gwegwe_drycell.py and runs it in parallel mode, with the lower flow
and energy models on a second process.
"""

import flopy
import pytest
from framework import TestFramework

cases = ["par_drycell_cnd", "par_drycell_cnd_nr"]


def build_models(idx, test):
    from test_gwe_gwegwe_drycell import build_models as build

    sim, dummy = build(idx, test)
    partitions = [
        ("gwf", 0),
        ("gwe", 0),
        ("gwfu", 0),
        ("gweu", 0),
        ("gwfd", 1),
        ("gwed", 1),
    ]
    flopy.mf6.ModflowUtlhpc(sim, partitions=partitions)
    return sim, dummy


def check_output(idx, test):
    from test_gwe_gwegwe_drycell import check_output as check

    check(idx, test)


@pytest.mark.parallel
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        compare=None,
        parallel=True,
        ncpus=2,
    )
    test.run()
