"""
Runs the simulation of test_gwf_tac_ifmod.py in parallel on three processes,

process 0: 'ref'
process 1: 'left'
process 2: 'right'

so the TAC status of the left model reaches the interface model through
parallel synchronization. The split models must match the serial reference.
"""

import pytest
from framework import TestFramework

cases = ["par-tac"]


def build_models(idx, test):
    from test_gwf_tac_ifmod import build_models as build

    return build(idx, test)


def check_output(idx, test):
    from test_gwf_tac_ifmod import check_output as check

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
        ncpus=3,
    )
    test.run()
