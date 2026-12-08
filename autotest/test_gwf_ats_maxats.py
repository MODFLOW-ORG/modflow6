"""
Test that an ATS PERIODDATA block has exactly MAXATS rows.

MAXATS must equal the number of PERIODDATA rows; too few rows, too many rows
and a negative MAXATS are all input errors.
"""

import flopy
import pytest

# period number, dt0, dtmin, dtmax, dtadj, dtfailadj
ROW1 = (0, 0.5, 0.1, 1.0, 2.0, 5.0)
ROW2 = (1, 0.5, 0.1, 1.0, 2.0, 5.0)
cases = {
    "match": (2, [ROW1, ROW2], None),
    "too-high": (2, [ROW1], "PERIODDATA row count (1) does not match MAXATS (2)"),
    "too-low": (
        1,
        [ROW1, ROW2],
        "line count exceeds input dimension. Expected rows=1",
    ),
    "negative": (-1, [ROW1, ROW2], 'Dimension "MAXATS" must not be negative'),
}


@pytest.mark.parametrize("case", cases)
def test_ats_maxats(function_tmpdir, targets, case):
    maxats, perioddata, errmsg = cases[case]
    sim = flopy.mf6.MFSimulation(sim_ws=str(function_tmpdir), exe_name=targets["mf6"])
    tdis = flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    ats = flopy.mf6.ModflowUtlats(
        tdis, maxats=maxats, perioddata=perioddata, filename="sim.ats"
    )
    flopy.mf6.ModflowIms(
        sim, linear_acceleration="BICGSTAB", inner_dvclose=1e-6, outer_dvclose=1e-6
    )
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, ncol=3)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 1.0], [(0, 0, 2), 0.0]]
    )
    sim.write_simulation(silent=True)

    # flopy may raise MAXATS to the number of rows, so set it in the file
    fpth = function_tmpdir / ats.filename
    lines = fpth.read_text().splitlines()
    lines = [
        f"  MAXATS  {maxats}" if ln.split()[:1] == ["MAXATS"] else ln for ln in lines
    ]
    fpth.write_text("\n".join(lines) + "\n")

    success, buff = sim.run_simulation(silent=True, report=True)
    if errmsg is None:
        assert success, "\n".join(buff)
    else:
        assert not success
        assert errmsg in " ".join(" ".join(buff).split())
