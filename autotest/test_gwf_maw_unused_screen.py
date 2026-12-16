"""
Test the note written when the screen elevations of a multi-aquifer well
connection are not used.

The SPECIFIED, THIEM, SKIN, and CUMULATIVE conductance equations use the top
and bottom of the connected cell in place of the screen. MEAN uses the screen,
and a SPECIFIED connection listed in the ANGLEDATA block keeps its screen.

Cases:
  - mawscrn_note  : partial screens with THIEM, SKIN, CUMULATIVE, and SPECIFIED
                    are counted; a full screen and a partial MEAN screen are not.
  - mawscrn_none  : full screens and a partial MEAN screen give no note.
  - mawscrn_angle : a partial SPECIFIED screen in the ANGLEDATA block is not
                    counted; a partial THIEM screen in the block is.
"""

import os
import re

import flopy
import pytest
from framework import TestFramework

cases = ["mawscrn_note", "mawscrn_none", "mawscrn_angle"]

nlay, nrow, ncol = 1, 1, 9
delr = delc = 10.0
top, botm = 10.0, 0.0
hk = 10.0
radius, sradius, hks = 0.1, 0.2, 5.0
partial = (8.0, 2.0)
full = (top, botm)

# wells for each case: (conductance equation, screen, listed in ANGLEDATA)
wells = {
    "mawscrn_note": [
        ("THIEM", partial, False),
        ("SKIN", partial, False),
        ("CUMULATIVE", partial, False),
        ("SPECIFIED", partial, False),
        ("THIEM", full, False),
        ("MEAN", partial, False),
    ],
    "mawscrn_none": [
        ("THIEM", full, False),
        ("CUMULATIVE", full, False),
        ("SPECIFIED", full, False),
        ("MEAN", partial, False),
    ],
    "mawscrn_angle": [
        ("SPECIFIED", partial, True),
        ("THIEM", partial, True),
    ],
}

# expected number of connections in the note
nunused = {"mawscrn_note": 4, "mawscrn_none": 0, "mawscrn_angle": 1}


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace)
    flopy.mf6.ModflowTdis(sim)
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=nlay, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=hk)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), top], [(0, 0, ncol - 1), top]]
    )

    packagedata, connectiondata, angledata, perioddata = [], [], [], []
    for ifno, (condeqn, (scrn_top, scrn_bot), angle) in enumerate(wells[name]):
        packagedata.append([ifno, radius, botm, top, condeqn, 1])
        cellid = (0, 0, ifno + 1)
        connectiondata.append([ifno, 0, cellid, scrn_top, scrn_bot, hks, sradius])
        if angle:
            angledata.append([ifno, 0, 0.0])
        perioddata.append([ifno, "rate", -1.0])

    kwargs = {}
    if angledata:
        kwargs = {"non_vertical_wells": True, "angledata": angledata}
    flopy.mf6.ModflowGwfmaw(
        gwf,
        packagedata=packagedata,
        connectiondata=connectiondata,
        perioddata={0: perioddata},
        **kwargs,
    )
    return sim


def check_output(idx, test):
    name = cases[idx]
    with open(os.path.join(test.workspace, "mfsim.lst")) as f:
        # the note is wrapped, so the line breaks are removed first
        text = " ".join(f.read().split())
    match = re.search(
        r"The screen top and bottom of (\d+) connections in multi-aquifer well "
        r"package (\S+) are not used",
        text,
    )
    if nunused[name] == 0:
        assert match is None, "unexpected note about unused screens"
    else:
        assert match is not None, "no note about unused screens"
        assert int(match.group(1)) == nunused[name], (
            f"note counts {match.group(1)} connections, expected {nunused[name]}"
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
