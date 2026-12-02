"""
Test the SFR PERIOD WIDTH setting and time series on RWID.

Reaches not connected to the aquifer carry a constant inflow with the default
(steady) formulation, so the depth of each reach in every period follows from
Manning's equation for its current width.

Cases:
  - sfr-width     : PERIOD WIDTH changes the width in period 2 and persists
                    in period 3; the listing echoes the width.
  - sfr-width-ts  : PERIOD WIDTH follows a time series; the listing echoes
                    the time-series name.
  - sfr-rwid-ts   : RWID in PACKAGEDATA follows a time series.
  - sfr-width-ovr : a PERIOD WIDTH in period 2 overrides the RWID time series.
  - sfr-width-xs  : WIDTH and CROSS_SECTION in the same period, in either row
                    order, give the same reach as one that starts at the new
                    width with the same cross section.
  - sfr-width-tsxs: a WIDTH from a time series and a CROSS_SECTION read in
                    period 2 give the same reach as one that starts at the
                    time-series width with the same cross section; a dry
                    reach that reads a table spanning 1.5 times its width
                    reports that span as its maximum width.
  - sfr-width-err : a WIDTH of zero is an error (xfail).
"""

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "sfr-width",
    "sfr-width-ts",
    "sfr-rwid-ts",
    "sfr-width-ovr",
    "sfr-width-xs",
    "sfr-width-tsxs",
    "sfr-width-err",
]

nper = 3
rlen = 1000.0
slope = 1.0e-3
man = 0.03
inflow = 1.0
rtp = 10.0
# width in effect in each period, for the cases that check Manning's equation
widths = {
    "sfr-width": [10.0, 20.0, 20.0],
    "sfr-width-ts": [10.0, 20.0, 30.0],
    "sfr-rwid-ts": [10.0, 20.0, 30.0],
    "sfr-width-ovr": [10.0, 15.0, 15.0],
}
# cross-section fractions of the width, heights, and roughness fractions
xs_table = [
    (0.0, 2.0, 1.0),
    (0.2, 0.5, 1.0),
    (0.4, 0.0, 1.0),
    (0.6, 0.0, 1.0),
    (0.8, 0.5, 1.0),
    (1.0, 2.0, 1.0),
]


def depth(q, w):
    # wide rectangular channel with the wetted perimeter equal to the width
    return (q * man / (w * np.sqrt(slope))) ** 0.6


def width_echo(path, kper):
    # WIDTH row of the SFR PERIOD echo in the model listing file
    lines = path.read_text().splitlines()
    i = next(i for i, s in enumerate(lines) if f"DATA FOR PERIOD{kper:7d}" in s)
    for line in lines[i + 4 :]:
        if line.startswith(" ---"):
            break
        if "WIDTH" in line:
            return line.split()[2]
    return None


def build_models(idx, test):
    name = cases[idx]
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=test.workspace, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim, time_units="seconds", nper=nper, perioddata=[(1.0, 1, 1.0)] * nper
    )
    flopy.mf6.ModflowIms(sim)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, length_units="meters", nlay=1, nrow=1, ncol=1, top=100.0, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=50.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 50.0)])

    nreach = {"sfr-width-xs": 3, "sfr-width-tsxs": 3}.get(name, 1)
    rwid = "w" if name in ("sfr-rwid-ts", "sfr-width-ovr") else 10.0
    # <ifno> <cellid> <rlen> <rwid> <rgrd> <rtp> <rbth> <rhk> <man> <ncon>
    #        <ustrf> <ndv>
    packagedata = [
        (n, -1, -1, -1, rlen, rwid, slope, rtp, 1.0, 0.0, man, 0, 1.0, 0)
        for n in range(nreach)
    ]
    perioddata = {0: [(n, "inflow", inflow) for n in range(nreach)]}
    if name == "sfr-width":
        perioddata[1] = [(0, "width", 20.0)]
    elif name == "sfr-width-ts":
        perioddata[0].append((0, "width", "w"))
    elif name == "sfr-width-ovr":
        perioddata[1] = [(0, "width", 15.0)]
    elif name == "sfr-width-err":
        perioddata[1] = [(0, "width", 0.0)]
    elif name == "sfr-width-tsxs":
        tab = f"{name}.sfr.tab"
        flopy.mf6.ModflowUtlsfrtab(
            gwf, nrow=len(xs_table), ncol=3, table=xs_table, filename=tab
        )
        # reach 2 starts at the time-series width of period 2
        packagedata[1] = packagedata[1][:5] + (20.0,) + packagedata[1][6:]
        perioddata[0] += [(0, "width", "w"), (1, "cross_section", tab)]
        # reach 3 is dry and reads a table spanning 1.5 times its width
        wide = f"{name}.wide.tab"
        flopy.mf6.ModflowUtlsfrtab(
            gwf,
            nrow=len(xs_table),
            ncol=3,
            table=[(1.5 * x, h, r) for x, h, r in xs_table],
            filename=wide,
            pname="wide",
        )
        perioddata[0] = [row for row in perioddata[0] if row[0] != 2]
        perioddata[1] = [(0, "cross_section", tab), (2, "cross_section", wide)]
    elif name.endswith("-xs"):
        tab = f"{name}.sfr.tab"
        flopy.mf6.ModflowUtlsfrtab(
            gwf, nrow=len(xs_table), ncol=3, table=xs_table, filename=tab
        )
        # reach 3 starts at the new width
        packagedata[2] = packagedata[2][:5] + (20.0,) + packagedata[2][6:]
        perioddata[0].append((2, "cross_section", tab))
        perioddata[1] = [
            (0, "cross_section", tab),
            (0, "width", 20.0),
            (1, "width", 20.0),
            (1, "cross_section", tab),
        ]
    sfr = flopy.mf6.ModflowGwfsfr(
        gwf,
        print_input=True,
        unit_conversion=1.0,
        nreaches=nreach,
        packagedata=packagedata,
        connectiondata=[(n,) for n in range(nreach)],
        perioddata=perioddata,
    )
    if name in ("sfr-width-ts", "sfr-rwid-ts", "sfr-width-ovr", "sfr-width-tsxs"):
        sfr.ts.initialize(
            filename=f"{name}.sfr.ts",
            timeseries=[(0.0, 10.0), (1.0, 20.0), (2.0, 30.0), (3.0, 30.0)],
            time_series_namerecord="w",
            interpolation_methodrecord="stepwise",
        )
    obs = []
    for n in range(nreach):
        obs += [
            (f"d{n}", "depth", (n,)),
            (f"w{n}", "wet-width", (n,)),
            (f"m{n}", "max-width", (n,)),
        ]
    sfr.obs.initialize(
        filename=f"{name}.sfr.obs", continuous={(f"{name}.bsv", "binary"): obs}
    )
    return sim, None


def check_output(idx, test):
    name = cases[idx]
    if name == "sfr-width-err":
        listing = (test.workspace / "mfsim.lst").read_text()
        assert "Width of reach 1 must be greater than zero" in listing
        return
    lst = test.workspace / f"{name}.lst"
    if name == "sfr-width":
        assert float(width_echo(lst, 2)) == 20.0
    elif name == "sfr-width-ts":
        assert width_echo(lst, 1) == "w"
    obs = flopy.utils.Mf6Obs(test.workspace / f"{name}.bsv", isBinary=True).get_data()
    assert obs.size == nper
    if name == "sfr-width-tsxs":
        # the table spans the full width, so the top width is the width
        assert np.allclose(obs["M0"], [10.0, 20.0, 30.0]), f"max width {obs['M0']}"
        assert np.allclose(obs["M1"], 20.0), f"max width {obs['M1']}"
        # the dry reach reports the span of its table, not its width
        assert np.allclose(obs["W2"], 0.0), f"wet width {obs['W2']}"
        assert np.allclose(obs["M2"], [10.0, 15.0, 15.0]), f"max width {obs['M2']}"
        # in period 2 the reach matches the one that started at 20
        for col in ("D", "W"):
            assert np.isclose(obs[f"{col}0"][1], obs[f"{col}1"][1], rtol=1e-10), (
                f"{col} {obs[f'{col}0'][1]} /= {obs[f'{col}1'][1]}"
            )
        return
    if name.endswith("-xs"):
        # in period 2 both row orders match the reach that started at 20
        for col in ("D", "W"):
            for n in range(2):
                assert np.isclose(obs[f"{col}{n}"][1], obs[f"{col}2"][1], rtol=1e-10), (
                    f"reach {n + 1}: {col} {obs[f'{col}{n}'][1]} /= {obs[f'{col}2'][1]}"
                )
        # and differ from period 1, when they were half as wide
        assert not np.isclose(obs["D0"][0], obs["D2"][0])
        for n in range(2):
            assert np.allclose(obs[f"M{n}"], [10.0, 20.0, 20.0]), (
                f"reach {n + 1}: max width {obs[f'M{n}']}"
            )
        assert np.allclose(obs["M2"], 20.0), f"max width {obs['M2']}"
        return
    for k, w in enumerate(widths[name]):
        assert np.isclose(obs["M0"][k], w), (
            f"period {k + 1}: max width {obs['M0'][k]} /= {w}"
        )
        assert np.isclose(obs["W0"][k], w), (
            f"period {k + 1}: wet width {obs['W0'][k]} /= {w}"
        )
        assert np.isclose(obs["D0"][k], depth(inflow, w), rtol=1e-6), (
            f"period {k + 1}: depth {obs['D0'][k]} /= {depth(inflow, w)}"
        )


@pytest.mark.parametrize("idx, name", enumerate(cases))
def test_mf6model(idx, name, function_tmpdir, targets):
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        targets=targets,
        xfail=name.endswith("-err"),
    )
    test.run()
