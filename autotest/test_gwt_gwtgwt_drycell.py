"""
Transport across a GWT-GWT exchange next to cells that go dry.

A two-layer cross section is simulated twice in one simulation: as a single
flow and transport model, and split into left and right models connected by
GWF-GWF and GWT-GWT exchanges. Lowering the head at the right boundary in the
second stress period dries cells of the upper layer near the split, and the
transport models make them inactive. The split concentrations must match the
single-model concentrations.

Cases:
  - drycell_tvd    : TVD advection, which uses cells beyond the exchange faces.
  - drycell_tvd_nr : as drycell_tvd with Newton-Raphson; the dry cells stay
                     active in transport and only their zero saturation keeps
                     dispersion out of them.
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["drycell_tvd", "drycell_tvd_nr"]
newton = [False, True]

nlay, nrow, ncol = 2, 1, 12
ncol_left = 6
delr, delc = 10.0, 10.0
top, botm = 10.0, [5.0, 0.0]
hk, ss, sy = 5.0, 1.0e-5, 0.1
strt = 8.0
hleft = 8.0
hright = [7.5, 1.0]
nper = 2
perioddata = [(100.0, 10, 1.0), (100.0, 20, 1.0)]
porosity = 0.3


def build_flow(sim, name, ncol_model, xoff, chd, use_newton):
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=name,
        save_flows=True,
        newtonoptions="NEWTON UNDER_RELAXATION" if use_newton else None,
    )
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol_model,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
        xorigin=xoff,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=hk, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=ss, sy=sy, transient={0: True})
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "ALL")]
    )
    return gwf


def build_transport(sim, name, ncol_model, xoff, cnc):
    gwt = flopy.mf6.ModflowGwt(sim, modelname=name, save_flows=True)
    flopy.mf6.ModflowGwtdis(
        gwt,
        nlay=nlay,
        nrow=nrow,
        ncol=ncol_model,
        delr=delr,
        delc=delc,
        top=top,
        botm=botm,
        xorigin=xoff,
    )
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="tvd")
    flopy.mf6.ModflowGwtdsp(gwt, alh=1.0, ath1=0.1)
    flopy.mf6.ModflowGwtmst(gwt, porosity=porosity)
    flopy.mf6.ModflowGwtssm(gwt)
    if cnc:
        flopy.mf6.ModflowGwtcnc(gwt, stress_period_data=cnc)
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord=f"{name}.ucn",
        saverecord=[("CONCENTRATION", "ALL")],
    )
    return gwt


def add_ims(sim, name, models, linear="bicgstab"):
    ims = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        outer_maximum=200,
        inner_maximum=300,
        inner_dvclose=1e-10,
        rcloserecord=1e-8,
        linear_acceleration=linear,
        filename=f"{name}.ims",
    )
    sim.register_ims_package(ims, models)


def chd_data(icol):
    # both layers on the left; the lower layer only on the right, so the
    # falling head there can drain the upper layer
    if icol == 0:
        return {
            kper: [((k, 0, icol), hleft) for k in range(nlay)] for kper in range(nper)
        }
    return {kper: [((nlay - 1, 0, icol), hright[kper])] for kper in range(nper)}


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)

    cnc_left = {0: [((k, 0, 0), 1.0) for k in range(nlay)]}
    ncol_right = ncol - ncol_left
    xright = ncol_left * delr

    # single models
    chd_full = {
        kper: chd_data(0)[kper] + chd_data(ncol - 1)[kper] for kper in range(nper)
    }
    build_flow(sim, "gwf", ncol, 0.0, chd_full, newton[idx])
    build_transport(sim, "gwt", ncol, 0.0, cnc_left)

    # split models
    build_flow(sim, "gwfl", ncol_left, 0.0, chd_data(0), newton[idx])
    build_flow(sim, "gwfr", ncol_right, xright, chd_data(ncol_right - 1), newton[idx])
    build_transport(sim, "gwtl", ncol_left, 0.0, cnc_left)
    build_transport(sim, "gwtr", ncol_right, xright, None)

    exgdata = [
        ((k, 0, ncol_left - 1), (k, 0, 0), 1, delr / 2, delr / 2, delc, 0.0, delr)
        for k in range(nlay)
    ]
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgmnamea="gwfl",
        exgmnameb="gwfr",
        nexg=len(exgdata),
        exchangedata=exgdata,
        auxiliary=["angldegx", "cdist"],
        newton=newton[idx],
        filename=f"{name}.gwfgwf",
    )
    flopy.mf6.ModflowGwtgwt(
        sim,
        exgmnamea="gwtl",
        exgmnameb="gwtr",
        gwfmodelname1="gwfl",
        gwfmodelname2="gwfr",
        adv_scheme="tvd",
        nexg=len(exgdata),
        exchangedata=exgdata,
        auxiliary=["angldegx", "cdist"],
        filename=f"{name}.gwtgwt",
    )
    for gwf, gwt in (("gwf", "gwt"), ("gwfl", "gwtl"), ("gwfr", "gwtr")):
        flopy.mf6.ModflowGwfgwt(
            sim,
            exgtype="GWF6-GWT6",
            exgmnamea=gwf,
            exgmnameb=gwt,
            filename=f"{gwt}.gwfgwt",
        )

    add_ims(sim, "flow", ["gwf"])
    add_ims(sim, "flowsplit", ["gwfl", "gwfr"])
    add_ims(sim, "tran", ["gwt"])
    add_ims(sim, "transplit", ["gwtl", "gwtr"])
    return sim, None


def load(ws, name, text):
    obj = flopy.utils.HeadFile(
        os.path.join(ws, f"{name}.{'hds' if text == 'HEAD' else 'ucn'}"),
        text=text,
    )
    return obj.get_alldata()


def check_output(idx, test):
    ws = test.workspace
    head = load(ws, "gwf", "HEAD")
    head_split = np.concatenate(
        [load(ws, "gwfl", "HEAD"), load(ws, "gwfr", "HEAD")], axis=-1
    )
    # an upper-layer cell within three columns of the split must go dry, so
    # that it is reached by the exchange; with Newton-Raphson the head of a dry
    # cell is below its bottom rather than the dry value
    dry = head[-1, 0, 0, :] < botm[0]
    assert dry[ncol_left : ncol_left + 3].any(), (
        f"no upper-layer cell next to the split went dry: {head[-1, 0, 0, :]}"
    )
    assert np.allclose(head, head_split, rtol=0.0, atol=1e-6), (
        "split heads differ from the single model"
    )

    conc = load(ws, "gwt", "CONCENTRATION")
    if newton[idx]:
        assert np.all(conc[-1, 0, 0, dry] > -1e29), (
            "transport cells that are dry in flow are inactive with Newton-Raphson"
        )
    else:
        assert np.all(conc[-1, 0, 0, dry] < -1e29), (
            "transport cells that are dry in flow are not inactive"
        )
    conc_split = np.concatenate(
        [load(ws, "gwtl", "CONCENTRATION"), load(ws, "gwtr", "CONCENTRATION")],
        axis=-1,
    )
    # with Newton-Raphson a dry cell holds no water, so its concentration is
    # left to the linear solver and is not compared
    compare = np.ones(conc.shape, dtype=bool)
    if newton[idx]:
        compare[:, 0] = head[:, 0] > botm[0]
    diff = np.abs(conc - conc_split)[compare]
    assert np.allclose(conc[compare], conc_split[compare], rtol=0.0, atol=1e-6), (
        f"split concentrations differ from the single model by up to {diff.max()}"
    )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
    )
    test.run()
