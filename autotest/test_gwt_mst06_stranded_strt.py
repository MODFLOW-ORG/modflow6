"""
Tests the stranded mass state of the MST Package (STRANDED_STATE FILEIN and
FILEOUT), which gives the stranded masses, the water volume that holds the
dissolved mass, and the drained fraction of the cell that holds the others, at
the start of a simulation or at its end.

A single cell, 10 m on each side and 10 m thick, starts half saturated with no
solute in the water. The specific yield is half the porosity, and the initial
state, written by the test, holds the stranded mass in the water retained in
the drained half of the cell.

Cases:
  - refill   : clean water injected at 12.5 m3/d raises the saturation from 0.5
               to 0.95; each time step returns the initial mass in proportion
               to the retained water taken back, so 90 percent is returned
               and the cell ends at 9 g/m3.
  - decay    : the cell stays drained with dissolved and sorbed stranded mass,
               which decay at their own rates as exact exponentials.
  - zero_order : the same cell with zero-order rates. With decay, the
               dissolved reservoir loses the rate times its retained water
               until it is empty and does not go negative; with production,
               as in an age simulation, both reservoirs grow linearly.
  - fmi      : the refill case with flows read from a budget file, after a
               first stress period in which the water table does not move,
               gives the same result.
  - restart  : a simulation started from the concentration and the stranded
               mass state that another wrote halfway through ends where a
               single simulation over both halves does.
  - restart_held : a cell with sorption drains from 0.6 to 0.4, so the mass it
               holds is held in 0.2 of the cell rather than the 0.6 drained at
               the restart, and rewets to 0.6; started from the last of the
               states saved at every time step, the second part matches a
               single simulation in concentration, stranded mass state, and
               budget.
  - restart_ss : the restart for a saturated cell with specific storage,
               sorption, and a specific yield less than the porosity that is
               pumped down and partly refilled; the solute in compressible
               storage is conserved, and the restart ends where a single
               simulation does.
  - fmi_ss   : the restart_ss cell with flows read from a budget file with the
               storage volumes saved matches the coupled simulation; without
               them, it does not.
  - errors   : FILEIN with LEGACY_STORAGE, sorbed mass without sorption, a
               negative mass, dissolved mass without retained water, stranded mass
               in a cell that starts saturated, a missing record, and a record
               for the wrong number of cells are errors (xfail).
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework
from test_gwt_mst06_stranded_cell import state_series, write_state

top, botm = 10.0, 0.0
delr = delc = 10.0
vcell = delr * delc * (top - botm)
porosity = 0.1
sy = 0.5 * porosity
rhob, kd = 1500.0, 1.0e-4
strt0 = 5.0
mass0 = 1000.0
qin = 12.5
# saturation rises by qin / (sy * area * thickness) per day
dsdt = qin / (sy * vcell)
state_in = "gwt.state.in"
state_out = "gwt.state.bin"
filein = {"stranded_state_fileinrecord": [(state_in,)]}


def add_flow(sim, strt, periods, ss=0.0, sy=sy, savvol=False):
    def add_ims(fname):
        return flopy.mf6.ModflowIms(
            sim,
            complexity="moderate",
            outer_dvclose=1e-10,
            inner_dvclose=1e-12,
            linear_acceleration="bicgstab",
            filename=fname,
        )

    gwf = flopy.mf6.ModflowGwf(
        sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON"
    )
    sim.register_ims_package(add_ims("gwf.ims"), ["gwf"])
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=1, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=1,
        k=10.0,
        save_flows=True,
        save_specific_discharge=True,
        save_saturation=True,
    )
    flopy.mf6.ModflowGwfsto(
        gwf,
        iconvert=1,
        ss=ss,
        sy=sy,
        transient={0: True},
        save_storage_volume=savvol,
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data={
            k: [[(0, 0, 0), q, 0.0]] for k, (_, q) in enumerate(periods)
        },
        auxiliary="CONCENTRATION",
        pname="WEL-1",
    )
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.cbc",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return add_ims


def add_transport(sim, add_ims, cinit, mst_kwargs, fmi=None):
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    sim.register_ims_package(add_ims("gwt.ims"), ["gwt"])
    flopy.mf6.ModflowGwtdis(
        gwt, nrow=1, ncol=1, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwtic(gwt, strt=cinit)
    kwargs = {
        "porosity": porosity,
        "save_flows": True,
        "stranded_filerecord": [("gwt.strand.bin",)],
        "stranded_state_filerecord": [(state_out,)],
    }
    kwargs.update(mst_kwargs)
    flopy.mf6.ModflowGwtmst(gwt, **kwargs)
    flopy.mf6.ModflowGwtssm(gwt, sources=[["WEL-1", "AUX", "CONCENTRATION"]])
    if fmi is not None:
        flopy.mf6.ModflowGwtfmi(gwt, packagedata=fmi)
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="gwt.ucn",
        budget_filerecord="gwt.cbc",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )


def get_model(ws, periods, nstp, mst_kwargs, strt=strt0, cinit=0.0, flow_kwargs=None):
    """Single cell with flow and transport solved together."""
    sim = flopy.mf6.MFSimulation(sim_name="cell", sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim,
        time_units="DAYS",
        nper=len(periods),
        perioddata=[(perlen, nstp, 1.0) for perlen, _ in periods],
    )
    add_ims = add_flow(sim, strt, periods, **(flow_kwargs or {}))
    add_transport(sim, add_ims, cinit, mst_kwargs)
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim


def read_array(ws, fname, text):
    f = flopy.utils.HeadFile(os.path.join(ws, fname), text=text, precision="double")
    times = np.array(f.get_times())
    return times, np.array([f.get_data(totim=t).flatten()[0] for t in times])


def assert_budget_closes(ws):
    disc = []
    model_budget = False
    with open(os.path.join(ws, "gwt.lst")) as f:
        for line in f:
            if "BUDGET FOR ENTIRE MODEL" in line:
                model_budget = True
            elif "PERCENT DISCREPANCY" in line and model_budget:
                disc.append(
                    float(line.replace("PERCENT DISCREPANCY =", " ").split()[0])
                )
                model_budget = False
    assert disc, "no model budget found in gwt.lst"
    assert np.allclose(disc, 0.0, atol=1e-2), f"model budget does not close {disc}"


def check_refill(ws, t0=0.0):
    """Check the refill that starts at time t0."""
    times, conc = read_array(ws, "gwt.ucn", "CONCENTRATION")
    _, held = state_series(ws / state_out, "STRAND-DSLV")
    _, total = read_array(ws, "gwt.strand.bin", "STRANDED")
    keep = times > t0
    times, conc, held, total = times[keep] - t0, conc[keep], held[keep], total[keep]
    # the drained part at the start, 0.5, returns as the saturation rises
    sat = strt0 / (top - botm) + dsdt * times
    expected = mass0 * (1.0 - (sat - 0.5) / 0.5)
    assert np.allclose(held, expected, rtol=1e-6), f"held {held} expected {expected}"
    assert np.allclose(total, held), "STRANDED is not the sum of the reservoirs"
    # the returned mass is the only solute in the water
    mobile = porosity * sat * vcell * conc
    assert np.allclose(mobile + held, mass0, rtol=1e-6), f"mass {mobile + held}"
    assert np.isclose(conc[-1], 0.9 * mass0 / (porosity * 0.95 * vcell), rtol=1e-6)


# inject clean water for 1.8 d, which raises the saturation to 0.95
refill = [(1.8, qin)]
# the initial mass, held in the water retained in the drained half of the cell
held0 = (porosity - sy) * 0.5 * vcell
state0 = {"STRAND-DSLV": mass0, "RETAINED": held0}


def test_refill(function_tmpdir, targets):
    def build(test):
        write_state(test.workspace / state_in, state0)
        return get_model(test.workspace, refill, 9, filein)

    def check(test):
        assert_budget_closes(test.workspace)
        check_refill(test.workspace)

    TestFramework(
        name="cell",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def test_decay(function_tmpdir, targets):
    lam_dslv, lam_srb = 0.1, 0.02
    msrb0 = 400.0

    def build(test):
        write_state(
            test.workspace / state_in,
            {"STRAND-SRB": msrb0, "HELD-SRB": 0.5} | state0,
        )
        return get_model(
            test.workspace,
            [(10.0, 0.0)],
            10,
            {
                "sorption": "linear",
                "bulk_density": rhob,
                "distcoef": kd,
                "first_order_decay": True,
                "decay": lam_dslv,
                "decay_sorbed": lam_srb,
            }
            | filein,
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        times, dslv = state_series(ws / state_out, "STRAND-DSLV")
        _, srb = state_series(ws / state_out, "STRAND-SRB")
        assert np.allclose(dslv, mass0 * np.exp(-lam_dslv * times), rtol=1e-10), dslv
        assert np.allclose(srb, msrb0 * np.exp(-lam_srb * times), rtol=1e-10), srb

    TestFramework(
        name="cell",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


# zero-order rates per volume of water and per mass of aquifer material; the
# dissolved reservoir empties after 5 d with decay
zero_order_cases = {"decay": (8.0, 2.0e-5), "production": (-0.5, -1.0e-5)}


@pytest.mark.parametrize("case", zero_order_cases.keys())
def test_zero_order(function_tmpdir, targets, case):
    gamma_dslv, gamma_srb = zero_order_cases[case]
    msrb0, held_srb = 400.0, 0.5

    def build(test):
        write_state(
            test.workspace / state_in,
            {"STRAND-SRB": msrb0, "HELD-SRB": held_srb} | state0,
        )
        return get_model(
            test.workspace,
            [(10.0, 0.0)],
            10,
            {
                "sorption": "linear",
                "bulk_density": rhob,
                "distcoef": kd,
                "zero_order_decay": True,
                "decay": gamma_dslv,
                "decay_sorbed": gamma_srb,
            }
            | filein,
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        times, dslv = state_series(ws / state_out, "STRAND-DSLV")
        _, srb = state_series(ws / state_out, "STRAND-SRB")
        # the dissolved rate acts on the retained water, the sorbed rate on
        # the aquifer material of the drained part
        msolid = held_srb * vcell * rhob
        dslv_expected = np.maximum(mass0 - gamma_dslv * held0 * times, 0.0)
        srb_expected = msrb0 - gamma_srb * msolid * times
        assert np.allclose(dslv, dslv_expected, rtol=1e-10, atol=1e-8), dslv
        assert np.allclose(srb, srb_expected, rtol=1e-10), srb
        assert dslv.min() >= 0.0, dslv

    TestFramework(
        name="cell",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def test_fmi(function_tmpdir, targets):
    # the saturation the simulation starts from cannot be read from a budget
    # file, so the water table is held still for the first stress period
    quiet = [(1.0, 0.0)]
    tdis = [(1.0, 1, 1.0), (refill[0][0], 9, 1.0)]

    def build(test):
        ws = test.workspace
        # the flow model runs first, in its own simulation
        fsim = flopy.mf6.MFSimulation(
            sim_name="flow", sim_ws=ws / "flow", exe_name=targets["mf6"]
        )
        flopy.mf6.ModflowTdis(fsim, time_units="DAYS", nper=2, perioddata=tdis)
        add_flow(fsim, strt0, quiet + refill)
        fsim.write_simulation(silent=True)
        success, _ = fsim.run_simulation(silent=True)
        assert success, "flow model failed"

        sim = flopy.mf6.MFSimulation(sim_name="cell", sim_ws=ws, exe_name="mf6")
        flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2, perioddata=tdis)
        write_state(ws / state_in, state0)

        def add_ims(fname):
            return flopy.mf6.ModflowIms(
                sim,
                complexity="moderate",
                outer_dvclose=1e-10,
                inner_dvclose=1e-12,
                linear_acceleration="bicgstab",
                filename=fname,
            )

        add_transport(
            sim,
            add_ims,
            0.0,
            filein,
            fmi=[
                ("GWFHEAD", os.path.join("flow", "gwf.hds")),
                ("GWFBUDGET", os.path.join("flow", "gwf.cbc")),
            ],
        )
        return sim

    def check(test):
        assert_budget_closes(test.workspace)
        check_refill(test.workspace, t0=quiet[0][0])

    TestFramework(
        name="cell",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


def run(path, periods, nstp, mst_kwargs, exe, strt=strt0, cinit=0.0, **kwargs):
    """Write and run the single cell, after writing a state file if given."""
    state = kwargs.pop("state", None)
    sim = get_model(path, periods, nstp, mst_kwargs, strt=strt, cinit=cinit, **kwargs)
    sim.exe_name = exe
    sim.write_simulation(silent=True)
    if state is not None:
        write_state(path / state_in, state)
    success, buff = sim.run_simulation(silent=True)
    assert success, f"simulation in {path} failed\n{buff}"


def restart_state(path):
    """The stranded mass state at the end of the run in path, as FILEIN reads."""
    return {
        name: state_series(path / state_out, name)[1][-1]
        for name in ("STRAND-DSLV", "STRAND-SRB", "STRAND-ET")
        + ("RETAINED", "HELD-SRB", "HELD-ET")
    }


def test_restart(function_tmpdir, targets):
    half = [(0.9, qin)]
    ws = function_tmpdir
    exe = targets["mf6"]

    # one simulation over both halves, and the first half alone
    run(ws / "full", [half[0], half[0]], 9, filein, exe, state=state0)
    run(ws / "first", half, 9, filein, exe, state=state0)

    # the second half starts from what the first half wrote
    hf = flopy.utils.HeadFile(ws / "first" / "gwf.hds")
    head = hf.get_data(totim=hf.get_times()[-1]).flatten()[0]
    _, conc = read_array(ws / "first", "gwt.ucn", "CONCENTRATION")
    second = {"stranded_state_fileinrecord": [(f"../first/{state_out}",)]}
    run(ws / "second", half, 9, second, exe, strt=head, cinit=conc[-1])

    _, cfull = read_array(ws / "full", "gwt.ucn", "CONCENTRATION")
    _, hfull = state_series(ws / "full" / state_out, "STRAND-DSLV")
    _, csecond = read_array(ws / "second", "gwt.ucn", "CONCENTRATION")
    _, hsecond = state_series(ws / "second" / state_out, "STRAND-DSLV")
    assert np.isclose(csecond[-1], cfull[-1], rtol=1e-6), (
        f"concentration {csecond[-1]} expected {cfull[-1]}"
    )
    assert np.isclose(hsecond[-1], hfull[-1], rtol=1e-6), (
        f"stranded mass {hsecond[-1]} expected {hfull[-1]}"
    )


# a cell with sorption and half the specific yield drains from 0.6 to 0.4
# and rewets to 0.6, over four time steps in each period
held_strt = 6.0
held_flow = {"sy": 0.5 * porosity}
held_q = 0.2 * held_flow["sy"] * vcell
held_periods = [(1.0, -held_q), (1.0, held_q)]
held_mst = {"sorption": "linear", "bulk_density": rhob, "distcoef": kd}


def test_restart_held(function_tmpdir, targets):
    ws = function_tmpdir
    exe = targets["mf6"]
    cinit = 10.0

    run(
        ws / "full",
        held_periods,
        4,
        held_mst,
        exe,
        held_strt,
        cinit,
        flow_kwargs=held_flow,
    )
    run(
        ws / "first",
        held_periods[:1],
        4,
        held_mst,
        exe,
        held_strt,
        cinit,
        flow_kwargs=held_flow,
    )

    # the mass is held in the 0.2 of the cell that drained, not the 0.6
    # drained at the restart
    state = restart_state(ws / "first")
    assert np.isclose(state["HELD-SRB"], 0.2, rtol=1e-6), f"{state['HELD-SRB']}"
    water = (porosity - held_flow["sy"]) * 0.2 * vcell
    assert np.isclose(state["RETAINED"], water, rtol=1e-6), f"{state['RETAINED']}"
    assert state["STRAND-DSLV"] > 0.0 and state["STRAND-SRB"] > 0.0, f"{state}"
    # the state was saved at every time step, and the last is read
    times, _ = state_series(ws / "first" / state_out, "STRAND-DSLV")
    assert len(times) == 4, f"state saved at {times}"

    _, head = read_array(ws / "first", "gwf.hds", "HEAD")
    _, conc = read_array(ws / "first", "gwt.ucn", "CONCENTRATION")
    run(
        ws / "second",
        held_periods[1:],
        4,
        held_mst | {"stranded_state_fileinrecord": [(f"../first/{state_out}",)]},
        exe,
        head[-1],
        conc[-1],
        flow_kwargs=held_flow,
    )

    # the second period of the full simulation and the restarted simulation
    full, second = ws / "full", ws / "second"
    _, cfull = read_array(full, "gwt.ucn", "CONCENTRATION")
    _, csecond = read_array(second, "gwt.ucn", "CONCENTRATION")
    assert np.allclose(csecond, cfull[4:], rtol=1e-10), f"{csecond} {cfull[4:]}"
    for name in restart_state(full):
        _, vfull = state_series(full / state_out, name)
        _, vsecond = state_series(second / state_out, name)
        assert np.allclose(vsecond, vfull[4:], rtol=1e-10, atol=1e-12), (
            f"{name} {vsecond} expected {vfull[4:]}"
        )
    # the cell is refilled to 0.6, so all of the stranded mass returns
    for name in ("STRAND-DSLV", "STRAND-SRB"):
        held = state_series(second / state_out, name)[1][-1]
        assert np.isclose(held, 0.0, atol=1e-6 * state[name]), f"{name} {held}"
    bfull = flopy.utils.CellBudgetFile(full / "gwt.cbc", precision="double")
    bsecond = flopy.utils.CellBudgetFile(second / "gwt.cbc", precision="double")
    for text in ("STORAGE-AQUEOUS", "STORAGE-SORBED", "STORAGE-STRANDED"):
        vfull = np.array([d.ravel()[0] for d in bfull.get_data(text=text)])
        vsecond = np.array([d.ravel()[0] for d in bsecond.get_data(text=text)])
        assert np.allclose(vsecond, vfull[4:], rtol=1e-10, atol=1e-12), (
            f"{text} {vsecond} expected {vfull[4:]}"
        )


# a saturated cell with specific storage, sorption, and a specific yield less
# than the porosity is pumped down, then partly refilled with clean water, so
# mass is stranded and returned
ss_cell = {"ss": 2.0e-3, "sy": 0.05}
ss_sorb = {"sorption": "linear", "bulk_density": rhob, "distcoef": kd}
ss_periods = [(1.0, -10.0), (1.0, 8.0)]
ss_strt = top + 0.5
ss_cinit = 10.0


def test_restart_ss(function_tmpdir, targets):
    # a restart continues the first simulation in a cell that started it
    # saturated
    ss = ss_cell["ss"]
    ws = function_tmpdir
    exe = targets["mf6"]

    def last(path, fname, text):
        return read_array(path, fname, text)[1][-1]

    def cell_mass(path):
        """Dissolved, sorbed, and stranded mass of the cell over time."""
        times, conc = read_array(path, "gwt.ucn", "CONCENTRATION")
        _, head = read_array(path, "gwf.hds", "HEAD")
        _, held = read_array(path, "gwt.strand.bin", "STRANDED")
        cbc = flopy.utils.CellBudgetFile(path / "gwf.cbc", precision="double")
        sat = np.array([r["sat"][0] for r in cbc.get_data(text="DATA-SAT")])
        sc1 = ss * vcell
        vss = sc1 * sat * (head - botm - 0.5 * (top - botm) * sat)
        water = porosity * vcell * sat + vss
        return times, conc * water + rhob * kd * conc * vcell * sat + held

    def ssm_mass(path):
        """Cumulative mass entering the cell from the well."""
        cbc = flopy.utils.CellBudgetFile(path / "gwt.cbc", precision="double")
        times = cbc.get_times()
        dt = np.diff(np.concatenate(([0.0], times)))
        rate = np.array(
            [cbc.get_data(text="SOURCE-SINK MIX", totim=t)[0]["q"][0] for t in times]
        )
        return np.cumsum(rate * dt)

    # one simulation over both periods, and the first period alone
    run(
        ws / "full", ss_periods, 5, ss_sorb, exe, ss_strt, ss_cinit, flow_kwargs=ss_cell
    )
    run(
        ws / "first",
        ss_periods[:1],
        5,
        ss_sorb,
        exe,
        ss_strt,
        ss_cinit,
        flow_kwargs=ss_cell,
    )

    # the second period starts from what the first wrote
    first = ws / "first"
    run(
        ws / "second",
        ss_periods[1:],
        5,
        ss_sorb | {"stranded_state_fileinrecord": [(f"../first/{state_out}",)]},
        exe,
        last(first, "gwf.hds", "HEAD"),
        last(first, "gwt.ucn", "CONCENTRATION"),
        flow_kwargs=ss_cell,
    )

    # the cell mass changes only by the solute the well removes
    vss0 = ss * vcell * (ss_strt - botm - 0.5 * (top - botm))
    mass0 = ss_cinit * (porosity * vcell + vss0 + rhob * kd * vcell)
    _, mass = cell_mass(ws / "full")
    expected = mass0 + ssm_mass(ws / "full")
    assert np.allclose(mass, expected, rtol=1e-8), f"mass {mass} expected {expected}"

    full = last(ws / "full", "gwt.ucn", "CONCENTRATION")
    second = last(ws / "second", "gwt.ucn", "CONCENTRATION")
    assert np.isclose(second, full, rtol=1e-6), (
        f"concentration {second} expected {full}"
    )
    for name in ("STRAND-DSLV", "STRAND-SRB"):
        full = state_series(ws / "full" / state_out, name)[1][-1]
        second = state_series(ws / "second" / state_out, name)[1][-1]
        assert np.isclose(second, full, rtol=1e-6), f"{name} {second} expected {full}"


@pytest.mark.parametrize("savvol", [True, False], ids=["stovol", "nostovol"])
def test_fmi_ss(function_tmpdir, targets, savvol):
    exe = targets["mf6"]
    tdis = [(perlen, 5, 1.0) for perlen, _ in ss_periods]
    ws = function_tmpdir

    def ims(sim):
        def add_ims(fname):
            return flopy.mf6.ModflowIms(
                sim,
                complexity="moderate",
                outer_dvclose=1e-10,
                inner_dvclose=1e-12,
                linear_acceleration="bicgstab",
                filename=fname,
            )

        return add_ims

    def run_sim(sim):
        sim.write_simulation(silent=True)
        success, _ = sim.run_simulation(silent=True)
        assert success, f"simulation in {sim.sim_path} failed"

    run(
        ws / "coupled",
        ss_periods,
        5,
        ss_sorb,
        exe,
        ss_strt,
        ss_cinit,
        flow_kwargs=ss_cell,
    )

    fsim = flopy.mf6.MFSimulation(sim_name="flow", sim_ws=ws / "flow", exe_name=exe)
    flopy.mf6.ModflowTdis(fsim, time_units="DAYS", nper=2, perioddata=tdis)
    add_flow(fsim, ss_strt, ss_periods, savvol=savvol, **ss_cell)
    run_sim(fsim)

    sim = flopy.mf6.MFSimulation(sim_name="cell", sim_ws=ws / "transport", exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2, perioddata=tdis)
    add_transport(
        sim,
        ims(sim),
        ss_cinit,
        ss_sorb,
        fmi=[("GWFHEAD", "../flow/gwf.hds"), ("GWFBUDGET", "../flow/gwf.cbc")],
    )
    run_sim(sim)

    _, ref = read_array(ws / "coupled", "gwt.ucn", "CONCENTRATION")
    _, val = read_array(ws / "transport", "gwt.ucn", "CONCENTRATION")
    match = [np.allclose(val, ref, rtol=1e-9)]
    for name in ("STRAND-DSLV", "STRAND-SRB"):
        _, ref = state_series(ws / "coupled" / state_out, name)
        _, val = state_series(ws / "transport" / state_out, name)
        match.append(np.allclose(val, ref, rtol=1e-9))
    assert all(match) == savvol, f"{match} with save_storage_volume {savvol}"


error_cases = {
    "legacy": (
        {
            "legacy_storage": True,
            "stranded_filerecord": None,
            "stranded_state_filerecord": None,
        },
        state0,
        strt0,
        "STRANDED_STATE FILEIN was specified but stranded mass is not simulated",
    ),
    "nosorption": (
        {},
        {"STRAND-SRB": mass0, "HELD-SRB": 0.5},
        strt0,
        "gives sorbed stranded mass but sorption is not active",
    ),
    "negative": (
        {},
        {"STRAND-DSLV": -mass0, "RETAINED": held0},
        strt0,
        "gives a negative stranded mass or retained water volume",
    ),
    "nowater": (
        {},
        {"STRAND-DSLV": mass0, "RETAINED": 0.0},
        strt0,
        "gives dissolved stranded mass but no retained water volume",
    ),
    "saturated": (
        {},
        state0,
        top + 1.0,
        "is fully saturated at the start of the simulation",
    ),
    "missing": (
        {},
        state0 | {"HELD-ET": None},
        strt0,
        "record DATA-HELD-ET was not found for the last time step in the file",
    ),
    "nodes": (
        {},
        {"nodes": 2},
        strt0,
        "record DATA-STRAND-DSLV does not have one value for each of the 1 cells",
    ),
}


@pytest.mark.parametrize("case", list(error_cases))
def test_errors(function_tmpdir, targets, case):
    mst_kwargs, state, strt, message = error_cases[case]

    def build(test):
        values = {k: v for k, v in state.items() if k != "nodes"}
        write_state(test.workspace / state_in, values, nodes=state.get("nodes", 1))
        return get_model(test.workspace, refill, 9, filein | mst_kwargs, strt=strt)

    def check(test):
        listing = (test.workspace / "mfsim.lst").read_text()
        assert message in " ".join(listing.split()), f"expected {message!r}"

    TestFramework(
        name="cell",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
        xfail=True,
    ).run()
