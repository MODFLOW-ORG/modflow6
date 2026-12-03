"""
Test that TVS changes to specific storage do not make heads depend on the datum.

A row of five cells with a constant head at one end and a well at the other is
at steady heads in period 1; TVS raises SS five-fold in period 2 with storage
change integration on. Each case runs confined cells and fully saturated
convertible cells, at datum 0 m and with all elevations raised by 1000 m. The
heads minus the shift must agree, and confined and convertible heads must match.

Cases:
  - tvs-dtm     : default specific storage formulation.
  - tvs-dtm-sco : SS_CONFINED_ONLY.
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["tvs-dtm", "tvs-dtm-sco"]
ss_confined_only = [False, True]
shifts = (0.0, 1000.0)
ncol = 5
top, bot, h0 = 10.0, 0.0, 20.0


def build_sim(name, ws, shift, iconvert, sco):
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(10.0, 10, 1.0)] * 2)
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=1e-10,
        inner_dvclose=1e-12,
        rcloserecord=1e-10,
        linear_acceleration="bicgstab",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf,
        nlay=1,
        nrow=1,
        ncol=ncol,
        delr=10.0,
        delc=10.0,
        top=top + shift,
        botm=bot + shift,
    )
    flopy.mf6.ModflowGwfic(gwf, strt=h0 + shift)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=iconvert, k=1.0)
    sto = flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=iconvert,
        ss=1e-4,
        sy=0.1,
        ss_confined_only=sco,
        transient={0: True},
    )
    sto.tvs.initialize(
        filename=f"{name}.tvs",
        perioddata={1: [((0, 0, j), "ss", 5e-4) for j in range(ncol)]},
    )
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), h0 + shift)])
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[((0, 0, ncol - 1), -0.05)])
    flopy.mf6.ModflowGwfoc(
        gwf, head_filerecord=f"{name}.hds", saverecord=[("HEAD", "ALL")]
    )
    return sim


def build_models(idx, test):
    name = cases[idx]
    return [
        build_sim(
            name,
            test.workspace / f"icv{iconvert}_shift{int(shift)}",
            shift,
            iconvert,
            ss_confined_only[idx],
        )
        for iconvert in (0, 1)
        for shift in shifts
    ]


def check_output(idx, test):
    name = cases[idx]
    runs = [(iconvert, shift) for iconvert in (0, 1) for shift in shifts]
    heads = {}
    for sim, (iconvert, shift) in zip(test.sims, runs):
        head = sim.get_model(name).output.head().get_alldata() - shift
        heads[(iconvert, shift)] = head
    for iconvert in (0, 1):
        diff = np.abs(heads[(iconvert, shifts[1])] - heads[(iconvert, 0.0)]).max()
        print(f"ICONVERT {iconvert}, maximum head difference between datums: {diff}")
        assert diff < 1e-6, (
            f"ICONVERT {iconvert} heads depend on the datum (maximum difference {diff})"
        )
    hmin = heads[(1, 0.0)].min()
    assert hmin > top, f"cells are not fully saturated (minimum head {hmin})"
    diff = np.abs(heads[(0, 0.0)] - heads[(1, 0.0)]).max()
    print(f"maximum difference between confined and convertible heads: {diff}")
    assert diff < 1e-6, (
        f"confined and convertible heads differ (maximum difference {diff})"
    )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
    )
    test.run()
