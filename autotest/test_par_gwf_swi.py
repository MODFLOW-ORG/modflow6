"""
Two-fluid SWI models in a parallel simulation. The SWI-SWI Exchange is not
implemented for parallel simulations, so the run must stop with an error.
Without the error, the two models would run without being coupled.
"""

import pytest
from framework import TestFramework
from test_gwf_swi03 import build_models

cases = ["par-swi03"]


def check_output(test):
    # each process that reaches the exchange writes the error
    lst = "".join(f.read_text() for f in test.workspace.glob("mfsim*.lst"))
    assert "The SWI-SWI Exchange cannot be used in a" in lst


@pytest.mark.parallel
@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(0, t),
        check=check_output,
        parallel=True,
        ncpus=2,
        xfail=True,
    )
    test.run()
