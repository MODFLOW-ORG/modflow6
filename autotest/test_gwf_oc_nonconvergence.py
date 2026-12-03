"""
Head is printed to the listing file for a time step that fails to
converge, unless the CONTINUE option is specified. Output control
does not request head printing for that time step.
"""

import flopy
import pytest

HEAD_HEADER = "HEAD IN LAYER   1 AT END OF TIME STEP   1 IN STRESS PERIOD    1"


@pytest.mark.parametrize("continue_", [False, True])
def test_head_printed_on_nonconvergence(function_tmpdir, targets, continue_):
    name = "oc_noncnv"
    sim = flopy.mf6.MFSimulation(
        sim_name=name,
        sim_ws=function_tmpdir,
        exe_name=targets["mf6"],
        continue_=continue_ or None,
    )
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(2.0, 2, 1.0)])
    flopy.mf6.ModflowIms(
        sim,
        outer_maximum=1,
        inner_maximum=1,
        outer_dvclose=1e-30,
        inner_dvclose=1e-30,
        rcloserecord=1e-30,
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=3, ncol=3, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfsto(gwf, sy=0.1, ss=1e-5, transient={0: True})
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 10.0)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 2, 2), -0.1)])
    flopy.mf6.ModflowGwfoc(gwf, printrecord=[("BUDGET", "LAST")])
    sim.write_simulation()

    success, _ = sim.run_simulation()
    assert success == continue_

    lst = (function_tmpdir / f"{name}.lst").read_text()
    assert "FAILED TO MEET SOLVER CONVERGENCE CRITERIA IN TIME STEP 1" in lst
    assert (HEAD_HEADER in lst) != continue_
