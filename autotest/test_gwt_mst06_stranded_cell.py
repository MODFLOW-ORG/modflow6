"""
Tests the MST stranded mass option against analytical solutions for a single
cell that a well drains and rewets.

The cell is 10 m on each side and starts at 100 g/m3, the example used by
Bedekar and others (written communication) to compare treatments of sorbed mass in a
cell whose water table moves. With the option, mass held out of the mobile
domain is returned when the cell rewets, so the solutions do not depend on the
length of the time step except where the concentration changes while the cell
drains. Every case that checks the budget also checks that the budget of the
stranded mass closes, that its transfers match the STORAGE-STRANDED term of the
model budget, and that it accounts for the stranded mass written to the binary
file.

Cases:
  - paper          : pump 25 m3/d for 2 d and inject clean water for 2 d, with
                     specific yield equal to the porosity; 50 g/m3 at the end
                     without sorption, and 7,500 g stranded, 20,000 g in the
                     cell, and 80 g/m3 at the end with sorption.
  - retained       : the same with half the specific yield and no sorption; the
                     water retained against drainage strands 2,500 g, and the
                     cell ends at 75 g/m3.
  - dilution       : the cell drains while clean water is injected; the
                     concentration and stranded mass converge to the analytical
                     solution as the time step is refined.
  - confined_start : the head starts above the top of the cell, with specific
                     storage; the mass stranded follows the STO-SY flow, and
                     the reservoir empties when the head returns above the top.
  - rise_above     : the cell starts partly saturated, drains, and rises above
                     its starting level into material that never drained; no
                     mass is created.
  - decay          : with half the specific yield, so that both phases are
                     stranded, the dissolved and sorbed mass decay at their own
                     rates while the cell stays drained, as exact
                     exponentials.
  - partial        : the cell drains from a saturation of 0.5 to 0.3 and
                     rewets to 0.4, so exactly half of the drained interval
                     resaturates and half of the stranded mass returns.
  - tiny_rewet     : the cell drains by 1e-7 of its thickness and rewets by
                     the same amount, and all of the mass stranded returns.
  - thickstrt      : a confined cell whose saturated thickness is set by the
                     starting head with THICKSTRT never drains, and no mass
                     is stranded, including in the first time step.
  - zero_then_solute: a cell without solute drains from a saturation of 1.0 to
                     0.5, gains solute, drains to 0.4, and rewets to 0.5; the
                     first drainage holds nothing, so all of the mass held by
                     the second returns.
  - cnc            : the paper case with the concentration held by the CNC
                     Package while the cell drains; no mass is stranded, and
                     the clean water injected after the CNC is removed dilutes
                     the cell to 50 g/m3.
  - cnc_rewet      : the paper case with the concentration held by the CNC
                     Package while the cell rewets; the 7,500 g stranded by
                     the pumping returns and leaves through the CNC Package.

The cases run with the Newton formulation of the flow model. The dilution,
rise_above, partial, and tiny_rewet cases, which start below the top of the
cell, also run with the standard formulation and give the same results; the
others start at or above the top of a cell drained only by a well, and the
standard formulation dries that cell in the first time step. The thickstrt
case uses THICKSTRT, which applies to the standard formulation, and runs with
it alone.
"""

import os

import flopy
import numpy as np
import pytest
from framework import TestFramework

top, botm = 10.0, 0.0
delr = delc = 10.0
area = delr * delc
vcell = area * (top - botm)
porosity = 0.1
rhob = 1500.0
kd = 1.0e-4
rhobkd = rhob * kd
cinit = 100.0
# pump, then inject clean water, at 25 m3/d; each entry is (length, wells)
paper = [(2.0, [(-25.0, 0.0)]), (2.0, [(25.0, 0.0)])]


def get_model(
    ws,
    periods,
    nstp,
    sy,
    sorb,
    strt=top,
    ss=0.0,
    strand=True,
    mst_kwargs=None,
    transport=True,
    newton=True,
    thickstrt=False,
    c0=cinit,
):
    """Single cell drained and rewetted by wells, with a GWF-GWT exchange.

    Without transport, only the flow model is built.
    """
    sim = flopy.mf6.MFSimulation(sim_name="cell", sim_ws=ws, exe_name="mf6")
    flopy.mf6.ModflowTdis(
        sim,
        time_units="DAYS",
        nper=len(periods),
        perioddata=[(perlen, nstp, 1.0) for perlen, _ in periods],
    )

    # the moderate settings damp the change in storage coefficient at the top
    # of the cell, where the cell starts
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
        sim,
        modelname="gwf",
        save_flows=True,
        newtonoptions="NEWTON" if newton else None,
    )
    sim.register_ims_package(add_ims("gwf.ims"), ["gwf"])
    flopy.mf6.ModflowGwfdis(
        gwf, nrow=1, ncol=1, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    # specific discharge and saturation are read by FMI when transport runs
    # in a separate simulation
    # with THICKSTRT, a negative ICELLTYPE makes the cell confined, with the
    # saturated thickness given by the starting head
    flopy.mf6.ModflowGwfnpf(
        gwf,
        icelltype=-1 if thickstrt else 1,
        thickstrt=thickstrt,
        k=10.0,
        save_flows=True,
        save_specific_discharge=True,
        save_saturation=True,
    )
    flopy.mf6.ModflowGwfsto(
        gwf, iconvert=0 if thickstrt else 1, ss=ss, sy=sy, transient={0: True}
    )
    flopy.mf6.ModflowGwfwel(
        gwf,
        stress_period_data={
            k: [[(0, 0, 0), q, c] for q, c in wells]
            for k, (_, wells) in enumerate(periods)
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
    if not transport:
        return sim

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    sim.register_ims_package(add_ims("gwt.ims"), ["gwt"])
    flopy.mf6.ModflowGwtdis(
        gwt, nrow=1, ncol=1, delr=delr, delc=delc, top=top, botm=botm
    )
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    kwargs = {"porosity": porosity, "save_flows": True}
    if sorb:
        kwargs.update(sorption="linear", bulk_density=rhob, distcoef=kd)
    if strand:
        kwargs.update(stranded_filerecord=[("gwt.strand.bin",)])
    else:
        kwargs.update(legacy_storage=True)
    if mst_kwargs is not None:
        kwargs.update(mst_kwargs)
    flopy.mf6.ModflowGwtmst(gwt, **kwargs)
    flopy.mf6.ModflowGwtssm(gwt, sources=[["WEL-1", "AUX", "CONCENTRATION"]])
    flopy.mf6.ModflowGwtoc(
        gwt,
        concentration_filerecord="gwt.ucn",
        budget_filerecord="gwt.cbc",
        saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "ALL")],
    )
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    return sim


def results(ws, sorb):
    """Times, heads, concentrations, stranded mass, and mass in the cell."""
    hf = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds"))
    times = np.array(hf.get_times())
    head = np.array([hf.get_data(totim=t).flatten()[0] for t in times])
    sat = np.clip((head - botm) / (top - botm), 0.0, 1.0)
    cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
    conc = np.array([cf.get_data(totim=t).flatten()[0] for t in times])
    sf = flopy.utils.HeadFile(os.path.join(ws, "gwt.strand.bin"), text="STRANDED")
    stranded = np.array([sf.get_data(totim=t).flatten()[0] for t in times])
    retard = porosity + (rhobkd if sorb else 0.0)
    mobile = retard * sat * vcell * conc
    return times, head, sat, conc, stranded, mobile + stranded


def strand_budget(ws):
    """Cumulative budgets of the stranded mass and of the transport model."""
    lst = os.path.join(ws, "gwt.lst")
    budgets = []
    for key in ("MASS BUDGET FOR STRANDED MASS", "MASS BUDGET FOR ENTIRE MODEL"):
        lb = flopy.utils.Mf6ListBudget(lst, budgetkey=key)
        budgets.append(lb.get_dataframes(diff=False, start_datetime=None)[1])
    return budgets


def held_mass(cum, phase):
    """Mass of one phase in the stranded mass, from its cumulative storage.

    A phase the model cannot strand is not in the budget and holds nothing.
    """
    if f"STORAGE-{phase}_OUT" not in cum:
        return np.zeros(len(cum))
    return (cum[f"STORAGE-{phase}_OUT"] - cum[f"STORAGE-{phase}_IN"]).to_numpy()


def net_in(cum, term):
    """Net mass that a stranded mass budget term carries into the reservoirs."""
    col_in = f"{term}_IN" if f"{term}_IN" in cum else term
    return cum[col_in] - cum[f"{term}_OUT"]


# records of the STRANDED_STATE file: masses, then the water volume the
# dissolved reservoir holds and the fraction of the cell that holds the others
STATE_RECORDS = (
    "STRAND-DSLV",
    "STRAND-SRB",
    "STRAND-ET",
    "RETAINED",
    "HELD-SRB",
    "HELD-ET",
)


def write_state(path, state, nodes=1, kstp=1, kper=1, model="GWT", package="MST"):
    """Write a STRANDED_STATE file for one time step.

    state maps a record name in STATE_RECORDS to its value in every cell; a
    record that is not given is zero, and one given as None is left out.
    """
    entry = np.dtype([("id1", "<i4"), ("id2", "<i4"), ("q", "<f8"), ("aux", "<f8")])
    with open(path, "wb") as f:
        for name in STATE_RECORDS:
            value = state.get(name, 0.0)
            if value is None:
                continue
            aux = "mass" if name.startswith("STRAND") else "held"
            np.array([kstp, kper], "<i4").tofile(f)
            f.write(f"DATA-{name}".rjust(16).encode())
            np.array([nodes, 1, -1, 6], "<i4").tofile(f)
            np.array([1.0, 1.0, 1.0], "<f8").tofile(f)
            for text in (model, package, model, package):
                f.write(text.ljust(16).encode())
            np.array([2], "<i4").tofile(f)
            f.write(aux.rjust(16).encode())
            np.array([nodes], "<i4").tofile(f)
            data = np.zeros(nodes, dtype=entry)
            data["id1"] = data["id2"] = np.arange(1, nodes + 1)
            data["aux"] = value
            data.tofile(f)


def state_series(path, name):
    """Times and values of one STRANDED_STATE record in the first cell."""
    cbc = flopy.utils.CellBudgetFile(path, precision="double")
    times = np.array(cbc.get_times())
    aux = "mass" if name.startswith("STRAND") else "held"
    records = cbc.get_data(text=f"DATA-{name}")
    return times, np.array([r[aux][0] for r in records])


def assert_budget_closes(ws):
    """The transport model budget and the stranded mass budget close.

    The stranded mass budget also has to agree with the STORAGE-STRANDED term of
    the model budget and with the stranded mass written to the binary file.
    """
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

    strand, model = strand_budget(ws)
    assert np.allclose(strand["PERCENT_DISCREPANCY"], 0.0, atol=1e-2), (
        f"stranded mass budget does not close {strand['PERCENT_DISCREPANCY']}"
    )
    # mass leaving the mobile domain is mass entering the stranded mass
    # the listing file carries about seven significant digits, so a net
    # transfer between large gross terms is known only to a part in a million
    # of those terms at the same time
    # the evapotranspiration terms are reported together, and only for a model
    # with a sink that can leave solute behind; DECAY-ET also needs decay
    et_terms = ("STORAGE-ET", "ET-DEPOSIT", "RECHARGE-FLUSH")
    present = [f"{t}_OUT" in strand for t in et_terms]
    assert all(present) or not any(present), f"ET terms {present}"
    terms = ("MOBILE-DOMAIN", "ET-DEPOSIT", "RECHARGE-FLUSH")
    terms = [t for t in terms if f"{t}_OUT" in strand]
    gross = sum(
        strand[c].to_numpy()
        for t in terms
        for c in (f"{t}_IN" if f"{t}_IN" in strand else t, f"{t}_OUT")
    )
    atol = np.maximum(1e-2, 1e-6 * gross)
    to_strand = sum(net_in(strand, t) for t in terms)
    from_mobile = model["STORAGE-STRANDED_OUT"] - model["STORAGE-STRANDED_IN"]
    assert np.all(np.isclose(to_strand, from_mobile, rtol=1e-5, atol=atol)), (
        f"stranded mass gained {to_strand.to_numpy()} and the mobile domain "
        f"lost {from_mobile.to_numpy()}"
    )
    held = (
        held_mass(strand, "AQUEOUS")
        + held_mass(strand, "SORBED")
        + held_mass(strand, "ET")
    )
    sf = flopy.utils.HeadFile(os.path.join(ws, "gwt.strand.bin"), text="STRANDED")
    saved = np.array([sf.get_data(totim=t).ravel()[0] for t in strand.index])
    assert np.allclose(held, saved, rtol=1e-5, atol=1e-2), (
        f"the stranded mass budget holds {held} and the file {saved}"
    )


def run_framework(function_tmpdir, targets, build, check):
    TestFramework(
        name="cell",
        workspace=function_tmpdir,
        targets=targets,
        build=build,
        check=check,
    ).run()


@pytest.mark.parametrize("nstp", [1, 10])
@pytest.mark.parametrize("sorb", [False, True])
def test_paper(function_tmpdir, targets, sorb, nstp):
    def build(test):
        return get_model(test.workspace, paper, nstp, porosity, sorb)

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, sat, conc, stranded, mass = results(ws, sorb)
        mid = nstp - 1
        # pumping removes 5,000 g of dissolved mass at 100 g/m3; with sorption
        # the 7,500 g sorbed on the half of the cell that drains is stranded
        assert np.isclose(sat[mid], 0.5), f"saturation after pumping {sat[mid]}"
        assert np.isclose(conc[mid], cinit), f"concentration {conc[mid]}"
        assert np.isclose(stranded[mid], 7500.0 if sorb else 0.0, atol=1e-6)
        assert np.isclose(mass[mid], 20000.0 if sorb else 5000.0)
        # the clean water dilutes 5,000 g in 100 m3, or 20,000 g in the water
        # and sorbate of the full cell, and returns all of the stranded mass
        assert np.isclose(sat[-1], 1.0), f"saturation after injection {sat[-1]}"
        assert np.isclose(conc[-1], 80.0 if sorb else 50.0), f"{conc[-1]}"
        assert np.isclose(stranded[-1], 0.0, atol=1e-6), f"{stranded[-1]}"
        assert np.isclose(mass[-1], 20000.0 if sorb else 5000.0), f"{mass[-1]}"

    run_framework(function_tmpdir, targets, build, check)


@pytest.mark.parametrize("nstp", [1, 10])
def test_retained(function_tmpdir, targets, nstp):
    # half of the drained pore space is retained against drainage
    periods = [(1.0, [(-25.0, 0.0)]), (1.0, [(25.0, 0.0)])]

    def build(test):
        return get_model(test.workspace, periods, nstp, 0.5 * porosity, False)

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, sat, conc, stranded, mass = results(ws, False)
        mid = nstp - 1
        # 25 m3 drains from 50 m3 of pore space, so 25 m3 at 100 g/m3 stays
        assert np.isclose(sat[mid], 0.5), f"saturation after pumping {sat[mid]}"
        assert np.isclose(conc[mid], cinit), f"concentration {conc[mid]}"
        assert np.isclose(stranded[mid], 2500.0), f"stranded {stranded[mid]}"
        # 7,500 g remain after 2,500 g are pumped out, in 100 m3 of water
        assert np.isclose(conc[-1], 75.0), f"concentration {conc[-1]}"
        assert np.isclose(stranded[-1], 0.0, atol=1e-6), f"{stranded[-1]}"
        assert np.isclose(mass[-1], 7500.0), f"mass {mass[-1]}"

    run_framework(function_tmpdir, targets, build, check)


@pytest.mark.parametrize("newton", [True, False], ids=["newton", "standard"])
def test_dilution(function_tmpdir, targets, newton):
    """Stranded mass converges to the analytical solution with the time step.

    A well removes 50 m3/d while another injects 25 m3/d of clean water, so the
    cell drains while it is diluted. For a well-mixed cell the concentration is
    C0 (S/S0)**p, with p = Qin theta / (R Q), and the stranded mass is
    rhob Kd V C0 S0 (1 - (S/S0)**(p + 1)) / (p + 1).
    """
    exe = str(targets["mf6"])
    s0 = 0.9
    qin, qnet = 25.0, 25.0
    periods = [(2.0, [(-50.0, 0.0), (qin, 0.0)])]
    p = qin * porosity / ((porosity + rhobkd) * qnet)
    ratio = (s0 - qnet * 2.0 / (porosity * vcell)) / s0
    cexact = cinit * ratio**p
    sexact = rhobkd * vcell * cinit * s0 * (1.0 - ratio ** (p + 1.0)) / (p + 1.0)

    errors = []
    for nstp in (4, 16, 64):
        ws = function_tmpdir / f"nstp{nstp}"
        sim = get_model(ws, periods, nstp, porosity, True, strt=s0 * top, newton=newton)
        sim.exe_name = exe
        sim.write_simulation(silent=True)
        success, buff = sim.run_simulation(silent=True)
        assert success, f"nstp={nstp} failed\n{buff}"
        assert_budget_closes(ws)
        _, _, _, conc, stranded, _ = results(ws, True)
        errors.append((abs(conc[-1] / cexact - 1.0), abs(stranded[-1] / sexact - 1.0)))

    # backward Euler is first order, so each fourfold refinement cuts the
    # error by about four
    errors = np.array(errors)
    assert np.all(errors[1:] < 0.3 * errors[:-1]), f"not converging {errors}"
    assert np.all(errors[-1] < 5e-3), f"error at 64 steps {errors[-1]}"


@pytest.mark.parametrize("nstp", [1, 4])
def test_confined_start(function_tmpdir, targets, nstp):
    # the head starts 2 m above the top of the cell, falls below it, and
    # returns; specific storage releases water above and below the top
    sy = 0.5 * porosity
    periods = [(1.0, [(-25.0, 0.0)]), (1.0, [(27.0, 0.0)])]

    def build(test):
        return get_model(
            test.workspace,
            periods,
            nstp,
            sy,
            True,
            strt=top + 2.0,
            ss=1.0e-3,
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, head, sat, conc, stranded, _ = results(ws, True)
        # only the water released by specific yield drains pore space; the
        # rest of the change in the mobile water volume is retained
        cbc = flopy.utils.CellBudgetFile(
            os.path.join(ws, "gwf.cbc"), precision="double"
        )
        stosy = np.array([np.ravel(r)[0] for r in cbc.get_data(text="STO-SY")])
        delt = 1.0 / nstp
        sat_old = np.concatenate(([1.0], sat[:-1]))
        drain = np.clip(sat_old - sat, 0.0, None)
        retained = np.clip(drain * porosity * vcell - stosy * delt, 0.0, None)
        expected = np.cumsum(retained * conc + drain * rhobkd * vcell * conc)
        assert sat[nstp - 1] < 1.0, "the cell did not drain"
        # the saturation computed from the heads differs slightly from the one
        # the flow model uses with the Newton formulation
        assert np.allclose(stranded[:nstp], expected[:nstp], rtol=1e-4), (
            f"stranded {stranded[:nstp]} expected {expected[:nstp]}"
        )
        assert head[-1] > top, f"the head did not return above the top {head[-1]}"
        assert np.isclose(stranded[-1], 0.0, atol=1e-6), f"{stranded[-1]}"

    run_framework(function_tmpdir, targets, build, check)


@pytest.mark.parametrize("newton", [True, False], ids=["newton", "standard"])
def test_rise_above(function_tmpdir, targets, newton):
    # the cell starts half saturated, drains to 0.3, and rises to 0.9
    nstp = 4
    periods = [(1.0, [(-20.0, 0.0)]), (1.0, [(60.0, 0.0)])]

    def build(test):
        return get_model(
            test.workspace, periods, nstp, porosity, True, strt=5.0, newton=newton
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, sat, conc, stranded, mass = results(ws, True)
        assert np.isclose(sat[-1], 0.9), f"saturation at the end {sat[-1]}"
        assert stranded.max() > 0.0, "no mass was stranded"
        assert np.isclose(stranded[-1], 0.0, atol=1e-6), f"{stranded[-1]}"
        # mass leaves only through the pumping well, at the concentration of
        # the cell; the clean water and the material that never drained add
        # none
        pumped = np.sum(20.0 * conc[:nstp] / nstp)
        initial = (porosity + rhobkd) * 0.5 * vcell * cinit
        assert np.isclose(mass[-1], initial - pumped, rtol=1e-6), (
            f"mass {mass[-1]} expected {initial - pumped}"
        )

    run_framework(function_tmpdir, targets, build, check)


def test_decay(function_tmpdir, targets):
    # pump for 1 d, from a saturation of 1.0 to 0.5, then leave the cell
    # drained for 10 d
    lam, lam_srb = 0.05, 0.02
    sy = 0.5 * porosity
    periods = [(1.0, [(-25.0, 0.0)]), (10.0, [(0.0, 0.0)])]

    def build(test):
        return get_model(
            test.workspace,
            periods,
            10,
            sy,
            True,
            mst_kwargs={
                "first_order_decay": True,
                "decay": lam,
                "decay_sorbed": lam_srb,
            },
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        strand, _ = strand_budget(ws)
        # no sink leaves solute behind, so no evapotranspiration terms
        assert "ET-DEPOSIT_OUT" not in strand, "unexpected ET terms"
        times = strand.index.to_numpy()
        dslv = held_mass(strand, "AQUEOUS")
        srb = held_mass(strand, "SORBED")
        # without decay, the drained half of the cell would strand 2,500 g
        # from the water retained against drainage and 7,500 g of sorbed
        # mass; a day of decay, in the cell and in the stranded mass, removes
        # a few percent of each
        assert 0.95 < dslv[0] / 2500.0 < 1.0, f"dissolved mass stranded {dslv[0]}"
        assert 0.95 < srb[0] / 7500.0 < 1.0, f"sorbed mass stranded {srb[0]}"
        # each phase decays at its own rate once the cell stops draining
        dt = times[-1] - times[0]
        assert np.isclose(dslv[-1], dslv[0] * np.exp(-lam * dt), rtol=1e-5), (
            f"dissolved {dslv} expected {dslv[0] * np.exp(-lam * dt)}"
        )
        assert np.isclose(srb[-1], srb[0] * np.exp(-lam_srb * dt), rtol=1e-5), (
            f"sorbed {srb} expected {srb[0] * np.exp(-lam_srb * dt)}"
        )

    run_framework(function_tmpdir, targets, build, check)


@pytest.mark.parametrize("nstp", [1, 4])
@pytest.mark.parametrize("newton", [True, False], ids=["newton", "standard"])
def test_partial(function_tmpdir, targets, newton, nstp):
    # pump 20 m3 to drain the cell from 0.5 to 0.3, then inject 10 m3 of clean
    # water to rewet it to 0.4
    periods = [(1.0, [(-20.0, 0.0)]), (1.0, [(10.0, 0.0)])]

    def build(test):
        return get_model(
            test.workspace, periods, nstp, porosity, True, strt=5.0, newton=newton
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, sat, _, stranded, _ = results(ws, True)
        mid = nstp - 1
        assert np.isclose(sat[mid], 0.3), f"saturation after pumping {sat[mid]}"
        assert np.isclose(sat[-1], 0.4), f"saturation after injection {sat[-1]}"
        assert stranded[mid] > 0.0, "no mass was stranded"
        # the mass is held in the 0.2 that drained, and 0.1 of it resaturates,
        # whether in one time step or several
        assert np.isclose(stranded[-1], 0.5 * stranded[mid], rtol=1e-9), (
            f"stranded {stranded[-1]} expected half of {stranded[mid]}"
        )

    run_framework(function_tmpdir, targets, build, check)


@pytest.mark.parametrize("newton", [True, False], ids=["newton", "standard"])
def test_tiny_rewet(function_tmpdir, targets, newton):
    # 1e-5 m3 drains 1e-7 of the thickness of a cell holding 100 m3 of
    # drainable water, and the same volume rewets it
    periods = [(1.0, [(-1.0e-5, 0.0)]), (1.0, [(1.0e-5, 0.0)])]

    def build(test):
        return get_model(
            test.workspace, periods, 1, porosity, True, strt=5.0, newton=newton
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, _, _, stranded, _ = results(ws, True)
        assert stranded[0] > 0.0, "no mass was stranded"
        assert np.isclose(stranded[-1], 0.0, atol=stranded[0] * 1e-6), (
            f"{stranded[-1]} of {stranded[0]} did not return"
        )

    run_framework(function_tmpdir, targets, build, check)


def test_thickstrt(function_tmpdir, targets):
    # a confined cell, half saturated by THICKSTRT, with no stresses
    periods = [(2.0, [(0.0, 0.0)])]

    def build(test):
        return get_model(
            test.workspace,
            periods,
            2,
            porosity,
            True,
            strt=5.0,
            ss=1.0e-5,
            newton=False,
            thickstrt=True,
        )

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, _, conc, stranded, _ = results(ws, True)
        assert np.allclose(stranded, 0.0), f"mass was stranded: {stranded}"
        assert np.allclose(conc, cinit), f"concentration changed: {conc}"

    run_framework(function_tmpdir, targets, build, check)


def test_zero_then_solute(function_tmpdir, targets):
    periods = [
        # pump 50 m3 of water without solute, from a saturation of 1.0 to 0.5
        (2.0, [(-25.0, 0.0)]),
        # replace the water with water at 100 g/m3 without moving the head
        (2.0, [(-25.0, 0.0), (25.0, 100.0)]),
        # pump 10 m3, from 0.5 to 0.4
        (1.0, [(-10.0, 0.0)]),
        # inject 10 m3 of clean water, from 0.4 back to 0.5
        (1.0, [(10.0, 0.0)]),
    ]

    def build(test):
        return get_model(test.workspace, periods, 1, porosity, True, c0=0.0)

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, sat, _, stranded, _ = results(ws, True)
        assert np.allclose(sat, [0.5, 0.5, 0.4, 0.5]), f"saturation {sat}"
        assert np.isclose(stranded[1], 0.0), f"stranded without solute {stranded}"
        assert stranded[2] > 0.0, f"no mass was stranded with solute {stranded}"
        # the mass came from the interval that rewets, so all of it returns
        assert np.isclose(stranded[3], 0.0, atol=stranded[2] * 1e-9), (
            f"{stranded[3]} of {stranded[2]} did not return"
        )

    run_framework(function_tmpdir, targets, build, check)


def test_cnc(function_tmpdir, targets):
    def build(test):
        sim = get_model(test.workspace, paper, 1, porosity, True)
        gwt = sim.get_model("gwt")
        # the concentration is held while the cell drains, and released for
        # the refill
        flopy.mf6.ModflowGwtcnc(
            gwt, stress_period_data={0: [[(0, 0, 0), cinit]], 1: []}
        )
        return sim

    def check(test):
        # no solute enters or leaves the cell after the CNC is removed, so the
        # budget terms are round-off and the mass is checked through the
        # concentration instead
        _, _, sat, conc, stranded, _ = results(test.workspace, True)
        assert np.allclose(sat, [0.5, 1.0]), f"saturation {sat}"
        assert np.allclose(stranded, 0.0), f"mass stranded at a CNC cell {stranded}"
        # half of the cell is refilled with clean water, and nothing returns
        assert np.isclose(conc[-1], 0.5 * cinit), f"concentration {conc}"

    run_framework(function_tmpdir, targets, build, check)


def test_cnc_rewet(function_tmpdir, targets):
    def build(test):
        sim = get_model(test.workspace, paper, 1, porosity, True)
        gwt = sim.get_model("gwt")
        # the concentration is held only while the cell rewets
        flopy.mf6.ModflowGwtcnc(
            gwt,
            stress_period_data={1: [[(0, 0, 0), cinit]]},
            save_flows=True,
        )
        return sim

    def check(test):
        ws = test.workspace
        assert_budget_closes(ws)
        _, _, sat, conc, stranded, _ = results(ws, True)
        assert np.allclose(sat, [0.5, 1.0]), f"saturation {sat}"
        assert np.isclose(stranded[0], 7500.0), f"stranded {stranded}"
        assert np.isclose(stranded[1], 0.0, atol=1e-6), f"stranded {stranded}"
        assert np.isclose(conc[-1], cinit), f"concentration {conc}"
        # the cell has no neighbors, so all that leaves through the CNC
        # Package is the mass that returned
        _, model = strand_budget(ws)
        cnc_out = model["CNC_OUT"].to_numpy()[-1] - model["CNC_IN"].to_numpy()[-1]
        assert np.isclose(cnc_out, 7500.0, rtol=1e-5), f"CNC removed {cnc_out}"

    run_framework(function_tmpdir, targets, build, check)
