"""
Tests that a horizontal flow barrier gives the same flow with XT3D as with the
standard conductance, for positive hydraulic characteristics and for zero and
negative values, which are multipliers of the face conductance.

Each model is one row of 10 cells with constant heads of 1 and 0 at the ends
and a barrier between columns 5 and 6. A standard and an XT3D model are built
for each hydraulic characteristic, all in one simulation. The flow across
every face is checked against the analytical flow of the row.

Cases:
  - hfb-xt3d     : XT3D in the coefficient matrix.
  - hfb-xt3d-rhs : XT3D on the right-hand side (XT3D RHS).
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["hfb-xt3d", "hfb-xt3d-rhs"]
xt3d_options = [True, [True, "rhs"]]

ncol = 10
k = 1.0
hydchrs = [1.0, 1e-3, 0.0, -0.1, -0.9, -1.0]


def expected_flow(hydchr):
    """Flow along the row with unit face conductances and one barrier."""
    nface = ncol - 1
    if hydchr > 0.0:
        resistance = nface + 1.0 / hydchr
    elif hydchr == 0.0:
        return 0.0
    else:
        resistance = (nface - 1) + 1.0 / -hydchr
    return 1.0 / resistance


def build_gwf(sim, name, hydchr, xt3d):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=ncol, top=1.0, botm=0.0, nogrb=True)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, xt3doptions=xt3d)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, ncol - 1), 0.0]]
    )
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[(0, 0, 4), (0, 0, 5), hydchr]])
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord=f"{name}.cbc", saverecord=[("BUDGET", "ALL")]
    )
    return gwf


def build_models(idx, test):
    sim = flopy.mf6.MFSimulation(
        sim_name=cases[idx], sim_ws=test.workspace, exe_name="mf6"
    )
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        linear_acceleration="bicgstab",
    )
    names = []
    for i, hydchr in enumerate(hydchrs):
        for prefix, xt3d in (("s", None), ("x", xt3d_options[idx])):
            name = f"{prefix}{i}"
            build_gwf(sim, name, hydchr, xt3d)
            names.append(name)
    sim.register_ims_package(ims, names)
    return sim, None


def check_output(idx, test):
    for i, hydchr in enumerate(hydchrs):
        q = expected_flow(hydchr)
        for prefix in ("s", "x"):
            name = f"{prefix}{i}"
            cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
            flowja = np.abs(cbc.get_data(text="FLOW-JA-FACE")[0].ravel())
            # -- each entry is a face flow, equal to q, or a cell's
            #    residual on the diagonal, close to zero
            ok = np.isclose(flowja, q, atol=1e-8) | (flowja < 1e-8)
            assert ok.all(), (
                f"{name}: HYDCHR {hydchr} face flows {flowja} should be {q:.6g}"
            )
            assert np.isclose(flowja.max(), q, atol=1e-8), (
                f"{name}: HYDCHR {hydchr} flow {flowja.max():.6g} should be {q:.6g}"
            )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
    )
    test.run()
