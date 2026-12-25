"""
Tests that a horizontal flow barrier gives the same flow with XT3D as with the
standard conductance, for positive hydraulic characteristics and for zero and
negative values, which are multipliers of the face conductance.

The row cases use one row of 10 cells with constant heads at the ends and a
barrier between columns 5 and 6. A standard and an XT3D model are built for
each hydraulic characteristic, all in one simulation, and the flows of the two
are compared.

Cases:
  - hfb-xt3d        : confined, XT3D in the coefficient matrix; flows are
                      also checked against the analytical flow of the row.
  - hfb-xt3d-rhs    : as hfb-xt3d, with XT3D on the right-hand side.
  - hfb-xt3d-unconf : convertible cells, partly saturated at the barrier.
  - hfb-xt3d-newton : as hfb-xt3d-unconf, with Newton.
  - hfb-xt3d-aniso  : 4 by 6 grid with rotated anisotropy and XT3D only; a
                      multiplier of 1 gives the heads without a barrier, and
                      a multiplier of 0 gives no flow across the barrier.
  - hfb-xt3d-aniso-newton : as hfb-xt3d-aniso, with convertible cells and
                      Newton.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "hfb-xt3d",
    "hfb-xt3d-rhs",
    "hfb-xt3d-unconf",
    "hfb-xt3d-newton",
    "hfb-xt3d-aniso",
    "hfb-xt3d-aniso-newton",
]

ncol = 10
k = 1.0
hydchrs = [1.0, 1e-3, 0.0, -0.1, -0.9, -1.0]
hydchrs_unconf = [1e-2, -0.3, 0.0]

# -- anisotropic grid; the barrier is between columns 3 and 4 in every row
nrow_aniso = 4
ncol_aniso = 6
k22_aniso = 0.1
angle1_aniso = 30.0
barrier_col = 2
hydchrs_aniso = [None, -1.0, 0.0]

atol = 1e-10


def expected_flow(hydchr):
    """Flow along the confined row with unit face conductances and one barrier."""
    nface = ncol - 1
    if hydchr > 0.0:
        resistance = nface + 1.0 / hydchr
    elif hydchr == 0.0:
        return 0.0
    else:
        resistance = (nface - 1) + 1.0 / -hydchr
    return 1.0 / resistance


def build_row(sim, name, hydchr, xt3d, unconfined):
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name, save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nrow=1, ncol=ncol, top=1.0, botm=0.0, nogrb=True)
    if unconfined:
        # -- heads of 0.8 and 0.3 leave the cells at the barrier partly saturated
        icelltype, strt, hleft, hright = 1, 0.6, 0.8, 0.3
    else:
        icelltype, strt, hleft, hright = 0, 0.5, 1.0, 0.0
    flopy.mf6.ModflowGwfnpf(gwf, k=k, icelltype=icelltype, xt3doptions=xt3d)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), hleft], [(0, 0, ncol - 1), hright]]
    )
    flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=[[(0, 0, 4), (0, 0, 5), hydchr]])
    flopy.mf6.ModflowGwfoc(
        gwf, budget_filerecord=f"{name}.cbc", saverecord=[("BUDGET", "ALL")]
    )


def build_aniso(sim, name, hydchr, newton):
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=name,
        save_flows=True,
        newtonoptions="NEWTON" if newton else None,
    )
    if newton:
        # -- heads of 0.8 and 0.3 leave the cells partly saturated
        icelltype, strt, hleft, hright = 1, 0.6, 0.8, 0.3
    else:
        icelltype, strt, hleft, hright = 0, 0.5, 1.0, 0.0
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=nrow_aniso, ncol=ncol_aniso, top=1.0, botm=0.0, nogrb=True
    )
    flopy.mf6.ModflowGwfnpf(
        gwf,
        k=k,
        k22=k22_aniso,
        angle1=angle1_aniso,
        icelltype=icelltype,
        xt3doptions=True,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    chd = []
    for i in range(nrow_aniso):
        chd.append([(0, i, 0), hleft])
        chd.append([(0, i, ncol_aniso - 1), hright])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    if hydchr is not None:
        hfb = []
        for i in range(nrow_aniso):
            hfb.append([(0, i, barrier_col), (0, i, barrier_col + 1), hydchr])
        flopy.mf6.ModflowGwfhfb(gwf, stress_period_data=hfb)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds",
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim)
    ims = flopy.mf6.ModflowIms(
        sim,
        inner_dvclose=1e-10,
        outer_dvclose=1e-10,
        outer_maximum=100,
        linear_acceleration="bicgstab",
    )
    names = []
    if name.startswith("hfb-xt3d-aniso"):
        newton = name == "hfb-xt3d-aniso-newton"
        for i, hydchr in enumerate(hydchrs_aniso):
            names.append(f"a{i}")
            build_aniso(sim, names[-1], hydchr, newton)
    else:
        xt3d = [True, "rhs"] if name == "hfb-xt3d-rhs" else True
        unconfined = name in ("hfb-xt3d-unconf", "hfb-xt3d-newton")
        values = hydchrs_unconf if unconfined else hydchrs
        for i, hydchr in enumerate(values):
            for prefix, options in (("s", None), ("x", xt3d)):
                names.append(f"{prefix}{i}")
                build_row(sim, names[-1], hydchr, options, unconfined)
        if name == "hfb-xt3d-newton":
            for model_name in names:
                sim.get_model(model_name).name_file.newtonoptions = "NEWTON"
    sim.register_ims_package(ims, names)
    return sim, None


def face_flows(test, name):
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")
    return cbc.get_data(text="FLOW-JA-FACE")[0].ravel()


def check_row(name, test):
    unconfined = name in ("hfb-xt3d-unconf", "hfb-xt3d-newton")
    values = hydchrs_unconf if unconfined else hydchrs
    for i, hydchr in enumerate(values):
        qs = face_flows(test, f"s{i}")
        qx = face_flows(test, f"x{i}")
        assert np.allclose(qx, qs, atol=atol), (
            f"HYDCHR {hydchr}: XT3D flows {qx} should equal standard flows {qs}"
        )
        if hydchr == 0.0:
            assert np.abs(qx).max() < atol, f"HYDCHR 0: XT3D flows {qx} should be zero"
        if not unconfined:
            q = expected_flow(hydchr)
            for prefix, qja in (("s", qs), ("x", qx)):
                flowja = np.abs(qja)
                # -- each entry is a face flow, equal to q, or a cell's
                #    residual on the diagonal, close to zero
                ok = np.isclose(flowja, q, atol=1e-8) | (flowja < 1e-8)
                assert ok.all(), (
                    f"{prefix}{i}: HYDCHR {hydchr} face flows {flowja} "
                    f"should be {q:.6g}"
                )
                assert np.isclose(flowja.max(), q, atol=1e-8), (
                    f"{prefix}{i}: HYDCHR {hydchr} flow {flowja.max():.6g} "
                    f"should be {q:.6g}"
                )


def check_aniso(test):
    heads = []
    for i in range(len(hydchrs_aniso)):
        hds = flopy.utils.HeadFile(test.workspace / f"a{i}.hds")
        heads.append(hds.get_data().ravel())
    assert np.allclose(heads[1], heads[0], atol=atol), (
        f"multiplier 1: heads {heads[1]} should equal heads without HFB {heads[0]}"
    )
    # -- the XT3D flow across a face depends on the neighbors of both cells,
    #    so a zero multiplier gives no flow only if it applies to all of them
    qja = face_flows(test, "a2")
    for i in range(nrow_aniso):
        n = i * ncol_aniso + barrier_col
        ipos = ja_position(n, n + 1)
        assert abs(qja[ipos]) < atol, (
            f"multiplier 0: flow {qja[ipos]:.3g} across the barrier in row {i + 1}"
        )


def ja_position(n, m):
    """Position of connection n-m in FLOW-JA-FACE for the anisotropic grid."""
    ipos = 0
    for node in range(nrow_aniso * ncol_aniso):
        i, j = divmod(node, ncol_aniso)
        # -- the cell itself, then its neighbors in increasing node order
        connections = [node]
        if i > 0:
            connections.append(node - ncol_aniso)
        if j > 0:
            connections.append(node - 1)
        if j < ncol_aniso - 1:
            connections.append(node + 1)
        if i < nrow_aniso - 1:
            connections.append(node + ncol_aniso)
        if node == n:
            return ipos + connections.index(m)
        ipos += len(connections)
    raise ValueError(f"no connection {n}-{m}")


def check_output(idx, test):
    name = cases[idx]
    if name.startswith("hfb-xt3d-aniso"):
        check_aniso(test)
    else:
        check_row(name, test)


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
