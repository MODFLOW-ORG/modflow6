"""
Conduction across a GWE-GWE exchange through cells that are dry.

A column of ten cells is simulated twice in one simulation: as a single flow and
energy model, and split into upper and lower models connected by vertical
GWF-GWF and GWE-GWE exchanges below the fifth cell. The water table starts in
the top cell and is lowered to the eighth cell in the second stress period, so
the cells on both sides of the exchange go dry during the simulation. Water at
the bottom of the column is held at a higher temperature than the starting
temperature, and heat reaches the dry upper cells only by conduction through
the solids. The top cell must warm, and the split temperatures must match the
single-model temperatures.

Cases:
  - drycell_cnd    : standard formulation; the dry cells are inactive in flow.
  - drycell_cnd_nr : Newton-Raphson; the dry cells stay active in flow.
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["drycell_cnd", "drycell_cnd_nr"]
newton = [False, True]

nlay, nrow, ncol = 10, 1, 1
nlay_upper = 5
delr, delc = 10.0, 10.0
top = 10.0
botm = [top - float(k + 1) for k in range(nlay)]
hk, ss, sy = 1.0, 1.0e-5, 0.1
hchd = [9.5, 2.5]
porosity = 0.3
strt_temp, tbot = 10.0, 20.0
rhow, cpw, lhv = 1000.0, 4183.0, 2454.0
rhos, cps = 1500.0, 760.0
ktw, kts = 0.5918 * 86400.0, 0.2700 * 86400.0
nper = 2
perioddata = [(1.0, 1, 1.0), (1000.0, 10, 1.0)]


def build_flow(sim, name, nlay_model, ztop, zbot, chd, use_newton):
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname=name,
        newtonoptions="NEWTON" if use_newton else None,
    )
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=nlay_model,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=ztop,
        botm=zbot,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=hchd[0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=hk, save_specific_discharge=True)
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=1, ss=ss, sy=sy, steady_state={0: True}, transient={1: True}
    )
    if chd:
        flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "LAST")]
    )
    return gwf


def build_energy(sim, name, nlay_model, ztop, zbot, ctp):
    gwe = flopy.mf6.ModflowGwe(sim, modelname=name)
    flopy.mf6.ModflowGwedis(
        gwe,
        nlay=nlay_model,
        nrow=nrow,
        ncol=ncol,
        delr=delr,
        delc=delc,
        top=ztop,
        botm=zbot,
    )
    flopy.mf6.ModflowGweic(gwe, strt=strt_temp)
    flopy.mf6.ModflowGweadv(gwe, scheme="upstream")
    flopy.mf6.ModflowGwecnd(gwe, alh=0.0, ath1=0.0, ktw=ktw, kts=kts)
    flopy.mf6.ModflowGweest(
        gwe,
        porosity=porosity,
        heat_capacity_water=cpw,
        density_water=rhow,
        latent_heat_vaporization=lhv,
        heat_capacity_solid=cps,
        density_solid=rhos,
    )
    if ctp:
        flopy.mf6.ModflowGwessm(gwe)
        flopy.mf6.ModflowGwectp(gwe, stress_period_data=ctp)
    flopy.mf6.ModflowGweoc(
        gwe,
        temperature_filerecord=f"{name}.ucn",
        saverecord=[("TEMPERATURE", "LAST")],
    )
    return gwe


def add_ims(sim, name, models):
    ims = flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-9,
        outer_maximum=100,
        inner_maximum=100,
        inner_dvclose=1e-10,
        rcloserecord=1e-8,
        linear_acceleration="bicgstab",
        filename=f"{name}.ims",
    )
    sim.register_ims_package(ims, models)


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=perioddata)

    zupper = botm[:nlay_upper]
    zlower = botm[nlay_upper:]
    nlay_lower = nlay - nlay_upper
    chd = {kper: [((nlay - 1, 0, 0), hchd[kper])] for kper in range(nper)}
    ctp = {0: [((nlay - 1, 0, 0), tbot)]}
    chd_lower = {kper: [((nlay_lower - 1, 0, 0), hchd[kper])] for kper in range(nper)}
    ctp_lower = {0: [((nlay_lower - 1, 0, 0), tbot)]}

    # single models
    build_flow(sim, "gwf", nlay, top, botm, chd, newton[idx])
    build_energy(sim, "gwe", nlay, top, botm, ctp)

    # split models
    build_flow(sim, "gwfu", nlay_upper, top, zupper, None, newton[idx])
    build_flow(sim, "gwfd", nlay_lower, zupper[-1], zlower, chd_lower, newton[idx])
    build_energy(sim, "gweu", nlay_upper, top, zupper, None)
    build_energy(sim, "gwed", nlay_lower, zupper[-1], zlower, ctp_lower)

    # vertical connection between the bottom upper cell and the top lower cell
    exgdata = [((nlay_upper - 1, 0, 0), (0, 0, 0), 0, 0.5, 0.5, delr * delc, 0.0, 1.0)]
    flopy.mf6.ModflowGwfgwf(
        sim,
        exgmnamea="gwfu",
        exgmnameb="gwfd",
        nexg=len(exgdata),
        exchangedata=exgdata,
        auxiliary=["angldegx", "cdist"],
        newton=newton[idx],
        filename=f"{name}.gwfgwf",
    )
    flopy.mf6.ModflowGwegwe(
        sim,
        exgmnamea="gweu",
        exgmnameb="gwed",
        gwfmodelname1="gwfu",
        gwfmodelname2="gwfd",
        adv_scheme="upstream",
        nexg=len(exgdata),
        exchangedata=exgdata,
        auxiliary=["angldegx", "cdist"],
        filename=f"{name}.gwegwe",
    )
    for gwf, gwe in (("gwf", "gwe"), ("gwfu", "gweu"), ("gwfd", "gwed")):
        flopy.mf6.ModflowGwfgwe(
            sim,
            exgtype="GWF6-GWE6",
            exgmnamea=gwf,
            exgmnameb=gwe,
            filename=f"{gwe}.gwfgwe",
        )

    add_ims(sim, "flow", ["gwf"])
    add_ims(sim, "flowsplit", ["gwfu", "gwfd"])
    add_ims(sim, "energy", ["gwe"])
    add_ims(sim, "energysplit", ["gweu", "gwed"])
    return sim, None


def load(ws, name, text):
    ext = "hds" if text == "HEAD" else "ucn"
    obj = flopy.utils.HeadFile(os.path.join(ws, f"{name}.{ext}"), text=text)
    return obj.get_alldata().reshape(nper, -1)


def check_output(idx, test):
    ws = test.workspace
    head = load(ws, "gwf", "HEAD")
    # the cells on both sides of the exchange are wet in the first period and
    # dry in the second; with Newton-Raphson the head of a dry cell is below its
    # bottom rather than the dry value
    dry = (head < np.array(botm)) | (head > 1e29)
    iexg = [nlay_upper - 1, nlay_upper]
    assert not dry[0, iexg].any(), f"cells next to the exchange not wet: {head[0]}"
    assert dry[1, : nlay_upper + 1].all(), (
        f"cells next to the exchange not dry: {head[1]}"
    )

    temp = load(ws, "gwe", "TEMPERATURE")
    assert temp[-1, 0] > strt_temp + 1.0, (
        f"the dry top cell was not warmed by conduction: {temp[-1, 0]}"
    )
    temp_split = np.concatenate(
        [load(ws, "gweu", "TEMPERATURE"), load(ws, "gwed", "TEMPERATURE")], axis=1
    )
    diff = np.abs(temp - temp_split).max()
    assert np.allclose(temp, temp_split, rtol=0.0, atol=1e-6), (
        f"split temperatures differ from the single model by up to {diff}"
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
