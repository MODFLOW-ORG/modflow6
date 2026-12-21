"""
Test that a negative CONN_LENGTH for a non-vertical multi-aquifer well
connection is treated as not specified, with one warning per package.

Five 60 degree connections with the same screen are simulated in identical
confined cells:

* negative5 - CONN_LENGTH of -5, treated as not specified
* negative1 - CONN_LENGTH of -1, treated as not specified
* none      - no CONN_LENGTH
* zero      - CONN_LENGTH of 0, treated as not specified without a warning
* positive  - CONN_LENGTH of 15, used as the in-cell screen length

The first four must have the same conductance, the fifth a different one, and a
single warning must report two negative values.
"""

import os
import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = ["mawnegconnlen"]

# grid and aquifer properties
nlay, nrow, ncol = 1, 1, 11
delr = delc = 20.0
top = 10.0
botm = 0.0
hk = 10.0
strt = top

# multi-aquifer well properties
radius = 0.25
angle = 60.0
mawrate = -1.0

# wells: (column, connection length)
wells = [(1, -5.0), (3, -1.0), (5, None), (7, 0.0), (9, 15.0)]
nnegative = sum(1 for _, c in wells if c is not None and c < 0.0)

nouter, ninner = 100, 100
hclose, rclose = 1e-9, 1e-9


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, version="mf6", sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(
        sim,
        outer_dvclose=hclose,
        outer_maximum=nouter,
        inner_maximum=ninner,
        inner_dvclose=hclose,
        rcloserecord=rclose,
        linear_acceleration="BICGSTAB",
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=hk, k33=hk)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), strt], [(0, 0, ncol - 1), strt]]
    )

    packagedata = []
    connectiondata = []
    angledata = []
    perioddata = []
    for ifno, (col, conn_len) in enumerate(wells):
        packagedata.append([ifno, radius, botm, strt, "MEAN", 1])
        connectiondata.append([ifno, 0, (0, 0, col), top, botm, hk, 2.0 * radius])
        if conn_len is None:
            angledata.append([ifno, 0, angle])
        else:
            angledata.append([ifno, 0, angle, conn_len])
        perioddata.append([ifno, "rate", mawrate])

    maw = flopy.mf6.ModflowGwfmaw(
        gwf,
        non_vertical_wells=True,
        packagedata=packagedata,
        connectiondata=connectiondata,
        angledata=angledata,
        perioddata={0: perioddata},
        pname="MAW-1",
    )
    obs = [(f"c{i + 1}", "conductance", i + 1, 1) for i in range(len(wells))]
    maw.obs.initialize(continuous={(f"{name}.maw.obs.bin", "binary"): obs})
    return sim


def check_output(idx, test):
    name = cases[idx]
    ws = test.workspace

    with open(os.path.join(ws, "mfsim.lst"), "r") as f:
        # the warnings are wrapped, so the line breaks are removed before the
        # message is searched for
        text = " ".join(f.read().split())
    pattern = (
        r"(\d+) CONN_LENGTH value\(s\) in the ANGLEDATA block of multi-aquifer "
        r"well package MAW-1 are less than zero and are treated as not specified\."
    )
    found = re.findall(pattern, text)
    assert len(found) == 1, f"expected one warning, found {len(found)}"
    assert int(found[0]) == nnegative, (
        f"warning reports {found[0]} negative values, expected {nnegative}"
    )

    obs = flopy.utils.Mf6Obs(
        os.path.join(ws, f"{name}.maw.obs.bin"), isBinary=True
    ).get_data()
    cond = [obs[f"C{i + 1}"][-1] for i in range(len(wells))]
    assert cond[2] > 0.0, f"conductance without CONN_LENGTH is {cond[2]}"
    for i in range(4):
        assert np.isclose(cond[i], cond[2], rtol=1e-12), (
            f"well {i + 1} conductance {cond[i]} differs from the conductance "
            f"without CONN_LENGTH {cond[2]}"
        )
    assert not np.isclose(cond[4], cond[2], rtol=1e-6), (
        "a positive CONN_LENGTH did not change the conductance"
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
