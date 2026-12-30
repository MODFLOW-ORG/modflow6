"""
Tests the TAC budget: the DATA-TAC record, its balance with storage, and the
budget table in the listing file.

A row of five cells, 100 m on each side, from 0 m to 10 m, has constant heads
of 8 m and 4 m at its ends. There are four stress periods of one 1-day time
step. Cells 2 and 3 are made inactive in period 2; cell 2 is reactivated with
HEAD 9 m in period 3 and cell 3 with HEADPREVIOUS in period 4.

Cases:
  - tac-acct    : convertible cells with a specific yield of 0.1; the water held
                  in a cell is the specific yield times its area times its head
                  above the bottom.
  - tac-acct-tvs: as tac-acct, with cell 2 given a specific yield of 0.25 by
                  TVS in the period it is reactivated, and cell 3 in the period
                  it is deactivated; the water added and the storage that
                  follows use the new specific yield, and the water removed
                  the old one.
  - tac-acct-tvsts: as tac-acct-tvs, with the specific yield given by a TVS
                  time series, which TVS applies at every time step.
  - tac-acct-ats: as tac-acct, with ATS and an outer iteration limit that fails
                  the first try of the reactivation step, among others; the
                  retried step adds the water of the reactivated cell once.
  - tac-acct-ats-tvs: as tac-acct-ats, with an outer iteration limit that
                  fails only the first try of period 4, and the specific yield
                  of cell 3 rising linearly from 0.1 to 0.3 in the first 0.25 d
                  of period 4 by a TVS time series; the water added uses the
                  mean specific yield of the retried, shorter time step.
  - tac-acct-ats-nbr: as tac-acct-ats, with cell 2 reactivated by HEADNEIGHBOR
                  in period 3; its only active neighbor is the constant head of
                  8 m, so the retried step keeps the neighbor value and adds
                  the water at 8 m once.
  - tac-acct-ats-ts: as tac-acct-ats, with the HEAD of cell 2 given by a time
                  series falling from 9 m to 5 m in period 3; the retried step
                  reads the series for its own, shorter length, so it adds the
                  same water as a run that starts period 3 with that length.
  - tac-acct-sssy: convertible cells with a specific yield of 0.1 and a
                  specific storage of 1e-4; the water held adds the specific
                  storage term, SS times the area times h squared over 2.
  - tac-acct-ss : confined cells with a specific storage of 1e-4; the water held
                  is measured from the cell middle (5 m), as STO measures it.

Checks:
  - DATA-TAC is in the budget file in every step, with no entries in period 1,
    and gives the water removed at deactivation (at the head of the previous
    step) and added at reactivation (at the reactivation head).
  - The water held in the active cells changes, in every step, by the water
    released from storage (STO-SY or STO-SS) plus the water TAC added minus the
    water it removed.
  - FloPy reads the TAC budget from the listing file; its GWF and STORAGE
    rates and cumulative volumes match the DATA-TAC records, and it balances.
  - The CELLSTATUS file has the status at the start and after each change.
"""

import re

import flopy
import numpy as np
import pytest
from framework import TestFramework

cases = [
    "tac-acct",
    "tac-acct-tvs",
    "tac-acct-tvsts",
    "tac-acct-ats",
    "tac-acct-ats-tvs",
    "tac-acct-ats-nbr",
    "tac-acct-ats-ts",
    "tac-acct-sssy",
    "tac-acct-ss",
]
nper = 4
ncol = 5
area = 100.0 * 100.0
thick = 10.0
sy = 0.1
ss = 1.0e-4
sy_tvs = 0.25
# cell (column index) given sy_tvs by TVS, and the first period (0-based) of it
tvs_cells = {"tac-acct-tvs": {1: 2, 2: 1}, "tac-acct-tvsts": {1: 2}}
# specific yield of cell 3 in tac-acct-ats-tvs, linear in time early in
# period 4, so the first try and the retried, shorter step have different means
sy_ramp = [(0.0, sy), (3.0, sy), (3.25, 0.3), (4.0, 0.3)]


def sy_mean(t0, t1):
    """Mean of the linear sy_ramp from t0 to t1, as TVS applies it."""
    tts, yts = zip(*sy_ramp)
    t = np.unique(np.concatenate(([t0, t1], [x for x in tts if t0 < x < t1])))
    return np.trapezoid(np.interp(t, tts, yts), t) / (t1 - t0)


# fails the first try of the reactivation step (period 3), among others
OUTER_MAXIMUM_ATS = 3
# fails only the first try of the reactivation step of period 4
OUTER_MAXIMUM_ATS_TVS = 3
hreact = 9.0
# head of the only active neighbor of cell 2 in period 3 (the constant head)
hneighbor = 8.0
chd_cols = (0, ncol - 1)
ats_cases = ("tac-acct-ats", "tac-acct-ats-tvs", "tac-acct-ats-nbr", "tac-acct-ats-ts")
# HEAD of cell 2 in tac-acct-ats-ts, falling through period 3
head_ts = [(0.0, hreact), (2.0, hreact), (3.0, 5.0), (4.0, 5.0)]
# length of the retried reactivation step: a failed step is halved, and the
# tries of 1 d and 0.5 d fail
dt_retry = 0.25


def build_models(idx, test):
    name = cases[idx]
    if name == "tac-acct-ats-ts":
        # the reference starts period 3 with the retried length and never fails
        ref = build_sim(name, test.workspace / "ref", dt3=dt_retry, fail=False)
        return [build_sim(name, test.workspace), ref]
    return build_sim(name, test.workspace), None


def build_sim(name, ws, dt3=1.0, fail=True):
    conv = name != "tac-acct-ss"
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=ws, exe_name="mf6")
    tdis = flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(1.0, 1, 1.0)] * nper)
    ims_kw = {}
    ats = name in ats_cases
    if ats:
        # steps keep their length (dtadj of one); a failed step is halved
        tdis.ats.initialize(
            maxats=nper,
            perioddata=[
                (kper, dt3 if kper == 2 else 1.0, 1e-3, 1.0, 1.0, 2.0)
                for kper in range(nper)
            ],
        )
        outer = (
            OUTER_MAXIMUM_ATS_TVS if name == "tac-acct-ats-tvs" else OUTER_MAXIMUM_ATS
        )
        if fail:
            ims_kw = {"outer_maximum": outer}
    flopy.mf6.ModflowIms(sim, inner_dvclose=1e-10, outer_dvclose=1e-10, **ims_kw)
    gwf = flopy.mf6.ModflowGwf(sim, modelname=name)
    flopy.mf6.ModflowGwfdis(
        gwf, nlay=1, nrow=1, ncol=ncol, delr=100.0, delc=100.0, top=thick, botm=0.0
    )
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=int(conv), k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=6.0)
    sto = flopy.mf6.ModflowGwfsto(
        gwf,
        save_flows=True,
        iconvert=int(conv),
        ss=ss if name in ("tac-acct-ss", "tac-acct-sssy") else 0.0,
        sy=sy if conv else 0.0,
        transient={0: True},
    )
    if name == "tac-acct-tvs":
        sto.tvs.initialize(
            perioddata={
                1: [[(0, 0, 2), "SY", sy_tvs]],
                2: [[(0, 0, 1), "SY", sy_tvs]],
            }
        )
    elif name == "tac-acct-tvsts":
        sto.tvs.initialize(perioddata={2: [[(0, 0, 1), "SY", "sy"]]})
        sto.tvs.ts.initialize(
            filename=f"{name}.ts",
            timeseries=[(0.0, sy), (2.0, sy_tvs), (4.0, sy_tvs)],
            time_series_namerecord="sy",
            interpolation_methodrecord="stepwise",
        )
    elif name == "tac-acct-ats-tvs":
        sto.tvs.initialize(perioddata={3: [[(0, 0, 2), "SY", "sy"]]})
        sto.tvs.ts.initialize(
            filename=f"{name}.ts",
            timeseries=sy_ramp,
            time_series_namerecord="sy",
            interpolation_methodrecord="linear",
        )
    flopy.mf6.ModflowGwfchd(
        gwf, stress_period_data=[[(0, 0, 0), 8.0], [(0, 0, ncol - 1), 4.0]]
    )
    if name == "tac-acct-ats-nbr":
        react2 = [(0, 0, 1), "HEADNEIGHBOR"]
    elif name == "tac-acct-ats-ts":
        react2 = [(0, 0, 1), "HEAD", "hts"]
    else:
        react2 = [(0, 0, 1), "HEAD", hreact]
    # the reference run (fail False) is read only for its DATA-TAC record
    tac = flopy.mf6.ModflowGwftac(
        gwf,
        cellstatus_filerecord=f"{name}.cellstatus" if fail else None,
        perioddata={
            1: [[(0, 0, 1), "INACTIVE"], [(0, 0, 2), "INACTIVE"]],
            2: [react2],
            3: [[(0, 0, 2), "HEADPREVIOUS"]],
        },
    )
    if name == "tac-acct-ats-ts":
        tac.ts.initialize(
            filename=f"{name}.tac.ts",
            timeseries=head_ts,
            time_series_namerecord="hts",
            interpolation_methodrecord="linear",
        )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord=f"{name}.hds" if fail else None,
        budget_filerecord=f"{name}.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")]
        if fail
        else [("BUDGET", "ALL")],
        printrecord=[("BUDGET", "ALL")],
    )
    return sim


def held_in_cell(name, h, j=None, kper=0, t=(0.0, 0.0)):
    """Water held in cell j at head h in period kper and time step t, as STO
    measures it."""
    first = tvs_cells.get(name, {}).get(j)
    if first is not None and kper >= first:
        return sy_tvs * area * h
    if name == "tac-acct-ats-tvs" and j == 2 and kper >= 3:
        return sy_mean(*t) * area * h
    if name == "tac-acct-sssy":
        # specific storage of a convertible cell below its top, h above bottom
        return sy * area * h + ss * area * h * h / 2.0
    if name != "tac-acct-ss":
        return sy * area * h
    return ss * area * thick * (h - thick / 2.0)


def check_listing_budget(fpth, cbc, steps, delt):
    """Compare the TAC budget FloPy reads with the DATA-TAC records."""
    lst = flopy.utils.Mf6ListBudget(fpth, budgetkey="VOLUME BUDGET FOR TAC")
    inc, cum = lst.get_incremental(), lst.get_cumulative()
    assert [tuple(ksp) for ksp in lst.get_kstpkper()] == steps

    # water removed from the model enters the TAC reservoir and water added
    # leaves it; a negative volume is on the opposite side of the budget, and
    # STORAGE is the net gain of the reservoir, so the budget balances
    keys = ("GWF_IN", "GWF_OUT", "STORAGE_IN", "STORAGE_OUT")
    total = dict.fromkeys(keys, 0.0)
    for i, ksp in enumerate(steps):
        tac = cbc.get_data(text="DATA-TAC", kstpkper=ksp)[0]
        add, rem = tac["VOLADDED"], tac["VOLREMOVED"]
        gain = rem.sum() - add.sum()
        vol = {
            "GWF_IN": rem[rem > 0].sum() - add[add < 0].sum(),
            "GWF_OUT": add[add > 0].sum() - rem[rem < 0].sum(),
            "STORAGE_IN": max(-gain, 0.0),
            "STORAGE_OUT": max(gain, 0.0),
        }
        for key, v in vol.items():
            total[key] += v
            assert np.isclose(inc[key][i], v / delt[i], rtol=1e-4, atol=1e-3), (
                ksp,
                key,
            )
            assert np.isclose(cum[key][i], total[key], rtol=1e-4, atol=1e-3), (ksp, key)
        # the budget balances to the four decimals of the listing
        assert abs(inc["IN-OUT"][i]) <= 1e-4, ksp
        assert abs(cum["IN-OUT"][i]) <= 1e-4, ksp

    # the model budget is read as before
    model = flopy.utils.Mf6ListBudget(fpth)
    assert [tuple(ksp) for ksp in model.get_kstpkper()] == steps
    assert "STO-SY_IN" in model.get_record_names() or (
        "STO-SS_IN" in model.get_record_names()
    )


def check_output(idx, test):
    name = cases[idx]
    stotexts = {"tac-acct-ss": ["STO-SS"], "tac-acct-sssy": ["STO-SS", "STO-SY"]}
    stotexts = stotexts.get(name, ["STO-SY"])
    hds = flopy.utils.HeadFile(test.workspace / f"{name}.hds")
    steps = hds.get_kstpkper()
    h = hds.get_alldata()[:, 0, 0, :]
    kpers = [kper for _, kper in steps]
    times = np.concatenate(([0.0], hds.get_times()))
    delt = np.diff(times)
    cbc = flopy.utils.CellBudgetFile(test.workspace / f"{name}.cbc")

    if name in ats_cases:
        text = (test.workspace / "mfsim.lst").read_text()
        failed = re.findall(r"Failed solution for step \d+ and period \d+", text)
        if name == "tac-acct-ats-tvs":
            assert "Failed solution for step 1 and period 4" in failed
        else:
            assert "Failed solution for step 1 and period 3" in failed

    added = np.zeros(len(steps))
    removed = np.zeros(len(steps))
    for i, ksp in enumerate(steps):
        tac = cbc.get_data(text="DATA-TAC", kstpkper=ksp)[0]
        added[i] = tac["VOLADDED"].sum()
        removed[i] = tac["VOLREMOVED"].sum()
        nodes = sorted(tac["node"])
        expected_nodes = [[], [2, 3], [2], [3]][ksp[1]] if ksp[0] == 0 else []
        assert nodes == expected_nodes, (ksp, nodes)

    check_listing_budget(test.workspace / f"{name}.lst", cbc, steps, delt)

    # water removed at the end-of-period-1 heads, added at the reactivation heads
    last1 = kpers.index(1) - 1
    vol_removed = held_in_cell(name, h[last1, 1]) + held_in_cell(name, h[last1, 2])
    assert np.isclose(removed.sum(), vol_removed, rtol=1e-10)
    added_per = [added[np.array(kpers) == kper].sum() for kper in range(nper)]
    first3 = kpers.index(2)
    t3 = (times[first3], times[first3 + 1])
    if name == "tac-acct-ats-ts":
        # the retried step has the length the reference starts period 3 with
        assert np.isclose(delt[first3], dt_retry), delt[first3]
        ref = flopy.utils.CellBudgetFile(test.workspace / "ref" / f"{name}.cbc")
        expected = ref.get_data(text="DATA-TAC", kstpkper=(0, 2))[0]["VOLADDED"].sum()
    else:
        h3 = hneighbor if name == "tac-acct-ats-nbr" else hreact
        expected = held_in_cell(name, h3, 1, 2, t3)
    assert np.isclose(added_per[2], expected, rtol=1e-10), (added_per[2], expected)
    first4 = kpers.index(3)
    t4 = (times[first4], times[first4 + 1])
    expected = held_in_cell(name, h[last1, 2], 2, 3, t4)
    assert np.isclose(added_per[3], expected, rtol=1e-10), (added_per[3], expected)

    # water held in active cells, other than constant-head cells
    def held(i):
        total = 0.0
        for j in range(ncol):
            if j in chd_cols or abs(h[i, j]) > 1e29:
                continue
            t = (times[i], times[i + 1])
            total += held_in_cell(name, h[i, j], j, kpers[i], t)
        return total

    status = flopy.utils.HeadFile(
        test.workspace / f"{name}.cellstatus", text="CELLSTATUS"
    ).get_alldata()[:, 0, 0, :]
    expected = [[1, 1, 1, 1, 1], [1, 0, 0, 1, 1], [1, 1, 0, 1, 1], [1, 1, 1, 1, 1]]
    assert np.array_equal(status, expected), status

    for i in range(1, len(steps)):
        release = 0.0
        for text in stotexts:
            sto = cbc.get_data(text=text, kstpkper=steps[i])[0]
            release += sto.sum() * delt[i]
        change = held(i) - held(i - 1)
        assert np.isclose(
            change, -release + added[i] - removed[i], rtol=1e-8, atol=1e-6
        ), (steps[i], change, release, added[i], removed[i])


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
