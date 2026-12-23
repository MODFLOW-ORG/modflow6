"""
Particles tracked with the ternary method along internal subcell edges,
in a field whose speed changes slightly along the flow.

Flow runs from the top left to the bottom right. Particles released on
the diagonal should travel exactly along internal subcell edges, to the
cell in the bottom right corner.
"""

from pathlib import Path

import flopy
import matplotlib.pyplot as plt
import pandas as pd
import pytest
from flopy.utils.gridutil import get_disv_kwargs
from framework import TestFramework
from prt_test_utils import get_model_name

simname = "prtedget"
# relative change in speed along the flow is about 2c per cell
cs = [5e-12, 2.239e-11, 1.778e-9, 4.467e-7]
cases = [f"{simname}{i}" for i in range(len(cs))]
nrow = ncol = 10
top, botm = 1.0, [0.0]
perlen, nstp = 1.0, 20
porosity = 0.1
TERM_NO_EXITS, TERM_NO_EXITS_SUB = 5, 9


def release_points():
    # cell (i, i) has center (i + 0.5, 9.5 - i), on the diagonal x + y = 10.
    # also release partway between the center and the corners, on the
    # internal subcell edges.
    pts = []
    for i in range(1, nrow - 1):
        icpl = i * ncol + i
        for f in (0.0, 0.3, -0.3):
            pts.append((icpl, i + 0.5 + f, 9.5 - i - f))
    return pts


def build_models(idx, test):
    c = cs[idx]
    mf6 = test.targets["mf6"]
    disv_kwargs = get_disv_kwargs(
        nlay=1, nrow=nrow, ncol=ncol, delr=1.0, delc=1.0, tp=top, botm=botm
    )

    gwf_sim = flopy.mf6.MFSimulation(
        sim_name=test.name, exe_name=mf6, sim_ws=test.workspace
    )
    # enough digits that the head curvature isn't rounded away
    gwf_sim.simulation_data.float_precision = 17
    gwf_sim.simulation_data.float_characters = 26
    flopy.mf6.ModflowTdis(gwf_sim, nper=1, perioddata=[(perlen, nstp, 1.0)])
    gwfname = get_model_name(test.name, "gwf")
    gwf = flopy.mf6.ModflowGwf(gwf_sim, modelname=gwfname, save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, **disv_kwargs)
    flopy.mf6.ModflowGwfnpf(gwf, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=top)
    chd = []
    for i in range(nrow):
        for j in range(ncol):
            s = (j + 0.5) - (nrow - i - 0.5)
            chd.append([(0, i * ncol + j), 20.0 - s - c * s * s])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(
        gwf,
        budget_filerecord=f"{gwfname}.bud",
        head_filerecord=f"{gwfname}.hds",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowIms(gwf_sim)

    prt_ws = Path(test.workspace) / "prt"
    prt_sim = flopy.mf6.MFSimulation(sim_name=test.name, exe_name=mf6, sim_ws=prt_ws)
    flopy.mf6.ModflowTdis(prt_sim, nper=1, perioddata=[(perlen, nstp, 1.0)])
    prtname = get_model_name(test.name, "prt")
    prt = flopy.mf6.ModflowPrt(prt_sim, modelname=prtname)
    flopy.mf6.ModflowPrtdisv(prt, **disv_kwargs)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    flopy.mf6.ModflowPrtprp(
        prt,
        pname="prp1",
        filename=f"{prtname}_1.prp",
        nreleasepts=len(release_points()),
        packagedata=[
            [irpt, (0, icpl), x, y, 0.5]
            for irpt, (icpl, x, y) in enumerate(release_points())
        ],
        perioddata={0: [("FIRST",)]},
        dev_forceternary=True,
        extend_tracking=True,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        pname="oc",
        trackcsv_filerecord=[f"{prtname}.trk.csv"],
    )
    flopy.mf6.ModflowPrtfmi(
        prt,
        packagedata=[
            ("GWFHEAD", Path(test.workspace) / f"{gwfname}.hds"),
            ("GWFBUDGET", Path(test.workspace) / f"{gwfname}.bud"),
        ],
    )
    ems = flopy.mf6.ModflowEms(prt_sim, pname="ems", filename=f"{prtname}.ems")
    prt_sim.register_solution_package(ems, [prt.name])
    return gwf_sim, prt_sim


def check_output(idx, test):
    prtname = get_model_name(test.name, "prt")
    trk = pd.read_csv(Path(test.workspace) / "prt" / f"{prtname}.trk.csv")
    assert not (trk.istatus == TERM_NO_EXITS_SUB).any(), (
        "particle(s) terminated in a subcell with no exit face:\n"
        f"{trk[trk.istatus == TERM_NO_EXITS_SUB]}"
    )
    last = trk.groupby("irpt").tail(1)
    assert len(last) == len(release_points())
    # every particle stays on the diagonal and ends up in the cell in the
    # bottom right corner
    assert ((trk.x + trk.y - 10.0).abs() < 1e-5).all()
    assert (last.icell == nrow * ncol).all(), last
    assert (last.istatus == TERM_NO_EXITS).all(), last


def plot_output(idx, test):
    prt_ws = Path(test.workspace) / "prt"
    trk = pd.read_csv(prt_ws / f"{get_model_name(test.name, 'prt')}.trk.csv")

    fig, ax = plt.subplots(figsize=(6, 6))
    for _, path in trk.groupby("irpt"):
        ax.plot(path.x, path.y, color="tab:blue")
    pts = release_points()
    ax.plot([p[1] for p in pts], [p[2] for p in pts], "ko", ms=3, label="release")
    ax.set_aspect("equal")
    ax.set_xlim(0, ncol)
    ax.set_ylim(0, nrow)
    ax.set_xticks(range(ncol + 1))
    ax.set_yticks(range(nrow + 1))
    ax.grid(color="0.85")
    ax.set_title(f"c = {cs[idx]}")
    ax.legend()
    fig.savefig(prt_ws / f"{test.name}.png")
    plt.show()


@pytest.mark.developmode
@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets, plot):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        plot=lambda t: plot_output(idx, t) if plot else None,
        targets=targets,
        compare=None,
    )
    test.run()
