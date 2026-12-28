"""
Test PRT-PRT exchange scenarios with one particle each.

Each case links flow and tracking models in a row. Each model
has one layer, one row and two columns of unit cells, and its
origin is placed so its west face meets the previous model's east
face. The first model has a CHD on the west face of its first
cell, the last a CHD on the east face of its last cell.
Consecutive models are connected through the east face of the
first model's last cell and the west face of the next model's
first cell.

Cases with an inactive row add a row beside the flow path and
make it inactive. With row 0 inactive, reduced and user node numbers
differ. With row 1 inactive, the flow path is not at the model origin.

Rotated cases turn the last model 180 degrees relative to the one
before it, so they are connected through both models' east faces,
and give the models different origins and rotations.

Vertical cases stack single-column, two-layer models instead,
connected through bottom and top faces, with a CHD on the top
face of the first model and the bottom face of the last.

The opposed case has two rows with flow in opposite directions, separated
by an inactive row, each with its own exchange connection and particles.

Each case checks where the particle terminates, and that it is in
the mass budget of each model on its path, entering and leaving once.
"""

from pathlib import Path

import flopy
import numpy as np
import pandas as pd
import pytest
from framework import TestFramework

simname = "prtprtc"
porosity = 0.1


def rotate(x, y, angrot):
    a = np.radians(angrot)
    return x * np.cos(a) - y * np.sin(a), x * np.sin(a) + y * np.cos(a)


# origin and rotation of the first model in the rotated cases, and
# the origin of the second, so that the second model's east face
# meets the first's
origin0 = (10.0, 20.0, 30.0)
origin1 = tuple(np.add(origin0[:2], rotate(4.0, 1.0, origin0[2]))) + (210.0,)

# Each case gives the CHD heads in the first and last model and
# the release model and point (model coordinates), and expects
# termination in a given model at a given point. A None coordinate
# is not checked.
CASES = {
    # flow from model 1 to model 2, particle crosses from 1 to 2
    "forward": {
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (1, (2.0, 0.5, 0.5)),
    },
    # flow from model 2 to model 1, particle in model 1 moves
    # away from the interface and leaves through the west CHD
    "sign": {
        "heads": (-1.0, 2.0),
        "release": (0, (0, 0, 1), (1.75, 0.5, 0.5)),
        "expect": (0, (0.0, 0.5, 0.5)),
    },
    # flow from model 2 to model 1, particle crosses from 2 to 1
    "reverse": {
        "heads": (-1.0, 2.0),
        "release": (1, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (0, (0.0, 0.5, 0.5)),
    },
    # a GHB on the north face of model 1's exchange cell takes
    # all the flow, the particle leaves through the model's
    # outer boundary there, not through the exchange
    "outer": {
        "heads": (2.0, -1.0),
        "ghb": ((0, 0, 1), -5.0, 100.0, 2),
        "release": (0, (0, 0, 1), (1.25, 0.5, 0.5)),
        "expect": (0, (None, 1.0, 0.5)),
    },
    # downward flow through stacked models
    "vertical": {
        "vertical": True,
        "heads": (5.0, 3.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 3.5)),
        "expect": (1, (0.5, 0.5, 0.0)),
    },
    # crossing from model 1 to model 2 with different origins and
    # rotations, a point a quarter along model 1's east face is a
    # quarter along model 2's east face from the other end
    "rotated": {
        "heads": (2.0, -1.0),
        "origins": [origin0, origin1],
        "release": (0, (0, 0, 0), (0.5, 0.25, 0.5)),
        "expect": (1, (0.0, 0.75, 0.5)),
    },
    # as above, crossing from model 2 to model 1
    "rotatedrev": {
        "heads": (-1.0, 2.0),
        "origins": [origin0, origin1],
        "release": (1, (0, 0, 0), (0.5, 0.75, 0.5)),
        "expect": (0, (0.0, 0.25, 0.5)),
    },
    # reduced and user node numbers differ in both models
    "inactive": {
        "flows": True,
        "inactive_row": 0,
        "heads": (2.0, -1.0),
        "release": (0, (0, 1, 0), (0.5, 0.5, 0.5)),
        "expect": (1, (2.0, 0.5, 0.5)),
    },
    # the exchange cells are not at the model origin, so
    # cell and model coordinates differ along the face
    "offset": {
        "inactive_row": 1,
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 1.25, 0.5)),
        "expect": (1, (2.0, 1.25, 0.5)),
    },
    # the first time step fails and is retried with a shorter step.
    # the particle crosses during the failed attempt, which must not
    # leave a second copy in model 2. a small well and storage make the
    # head change exceed the closure criterion only in the longer step.
    "retry": {
        "retry": True,
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (1, (2.0, 0.5, 0.5)),
    },
    # unconfined flow with a falling water table. The particle stays at the
    # same height relative to the water table, 0.9 of the saturated
    # thickness, in cells of either model.
    "watertable": {
        "icelltype": 1,
        "heads": (0.9, 0.3),
        "strt": 0.9,
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.81)),
        "expect": (1, (2.0, 0.5, 0.27)),
    },
    # three models, particle crosses two exchanges and is
    # tracked once in each model
    "chain": {
        "nmodels": 3,
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (2, (2.0, 0.5, 0.5)),
    },
    # the particle spends several time steps in each model, so
    # its mass is in storage between steps
    "slow": {
        "heads": (0.2, -0.1),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (1, (2.0, 0.5, 0.5)),
    },
    # flow from model 1 to model 2 in row 0 and from 2 to 1 in row 2.
    # two particles cross from 1 to 2 and one from 2 to 1 in one time
    # step, and the budgets count each direction separately
    "opposed": {
        "opposed": True,
        "inactive_row": 1,
        "nstp": 1,
        "heads": (2.0, -1.0),
        "releases": [
            (0, (0, 0, 0), (0.5, 2.25, 0.5)),
            (0, (0, 0, 0), (0.5, 2.75, 0.5)),
            (1, (0, 2, 0), (0.5, 0.5, 0.5)),
        ],
        "expects": [
            (1, (2.0, 2.25, 0.5)),
            (1, (2.0, 2.75, 0.5)),
            (0, (0.0, 0.5, 0.5)),
        ],
    },
    # the particle crosses in the last time step
    "laststep": {
        "nstp": 1,
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "expect": (1, (2.0, 0.5, 0.5)),
    },
    # model 2 leaves a gap after model 1, the exchange is rejected
    "gap": {
        "heads": (2.0, -1.0),
        "origins": [(0.0, 0.0, 0.0), (2.5, 0.0, 0.0)],
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "error": "faces do not coincide",
    },
    # the exchange joins the two ends of one model
    "periodic": {
        "nmodels": 1,
        "joins": [(0, 0)],
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "error": "periodic exchanges are not supported",
    },
    # no GWF-GWF exchange joins the named GWF models
    "badname": {
        "heads": (2.0, -1.0),
        "gwfmodelname2": "nosuchmodel",
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "error": "no matching GWF-GWF exchange",
    },
    # the GWF-GWF exchange has different connections
    "badconn": {
        "heads": (2.0, -1.0),
        "gwfcell2": (0, 0, 1),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "error": "no matching GWF-GWF exchange",
    },
    # each PRT model has its own solution
    "ems": {
        "separate_ems": True,
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "error": "must be in the same solution",
    },
    # each GWF model and its PRT model have their own process
    "ranks": {
        "parallel": True,
        "heads": (2.0, -1.0),
        "release": (0, (0, 0, 0), (0.5, 0.5, 0.5)),
        "error": "PRT6-PRT6 coupling have to be assigned to the same rank",
    },
}
cases = [f"{simname}{k}" for k in CASES]


def mname(name, kind, i):
    return f"{name[len(simname) :]}{kind}{i}"


def build_models(idx, test):
    name = cases[idx]
    case = CASES[name[len(simname) :]]
    nmodels = case.get("nmodels", 2)
    vertical = case.get("vertical", False)
    inactive_row = case.get("inactive_row")
    opposed = case.get("opposed", False)
    nrow = 3 if opposed else 1 if inactive_row is None else 2
    rows = [r for r in range(nrow) if r != inactive_row]
    hfirst, hlast = case["heads"]

    sim = flopy.mf6.MFSimulation(
        sim_name=name, exe_name=test.targets["mf6"], sim_ws=test.workspace
    )
    retry = case.get("retry", False)
    perioddata = [(1.0, 1, 1.0) if retry else (10.0, case.get("nstp", 10), 1.0)]
    tdis = flopy.mf6.ModflowTdis(sim, nper=1, perioddata=perioddata)
    if retry:
        tdis.ats.initialize(
            maxats=1,
            perioddata=[(0, 0.3, 1e-5, 0.3, 1.0, 5.0)],
            filename=f"{name}.ats",
        )
    ims = flopy.mf6.ModflowIms(
        sim,
        pname="ims",
        complexity="simple",
        outer_dvclose=1e-2 if retry else 1e-8,
        outer_maximum=1 if retry else 25,
        inner_dvclose=1e-8,
    )

    # (cellid, iflowface) of the inlet and outlet of each model
    def ends(i, row=rows[0]):
        if vertical:
            return ((0, 0, 0), -1), ((1, 0, 0), -2)
        if "origins" in case and i == nmodels - 1 and i > 0:
            return ((0, row, 1), 3), ((0, row, 0), 1)
        return ((0, row, 0), 1), ((0, row, 1), 3)

    origins = [(2.0 * i, 0.0, 0.0) for i in range(nmodels)]
    gwfs, prts = [], []
    for i in range(nmodels):
        if vertical:
            top = 2.0 * (nmodels - i)
            dis = {"nlay": 2, "ncol": 1, "top": top, "botm": [top - 1, top - 2]}
            xorigin, yorigin, angrot = 0.0, 0.0, 0.0
        else:
            dis = {"nlay": 1, "ncol": 2, "top": 1.0, "botm": [0.0]}
            xorigin, yorigin, angrot = case.get("origins", origins)[i]
        dis.update(
            {
                "nrow": nrow,
                "delr": 1.0,
                "delc": 1.0,
                "xorigin": xorigin,
                "yorigin": yorigin,
                "angrot": angrot,
            }
        )
        if inactive_row is not None:
            dis["idomain"] = [[[int(r in rows)] * dis["ncol"] for r in range(nrow)]]
        gwf = flopy.mf6.ModflowGwf(sim, modelname=mname(name, "gwf", i))
        flopy.mf6.ModflowGwfdis(gwf, **dis)
        strt = [2.0 - 2 * i, 1.0 - 2 * i] if retry else case.get("strt", 0.0)
        flopy.mf6.ModflowGwfic(gwf, strt=strt)
        if retry:
            flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0, transient={0: True})
            if i == 0:
                flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[[(0, 0, 1), 0.1]])
        flopy.mf6.ModflowGwfnpf(gwf, icelltype=case.get("icelltype", 0), k=1.0)
        chd = []
        for r in rows:
            inlet, outlet = ends(i, r)
            h0, h1 = (hlast, hfirst) if opposed and r == rows[1] else (hfirst, hlast)
            if i == 0:
                chd.append([inlet[0], h0, inlet[1]])
            if i == nmodels - 1:
                chd.append([outlet[0], h1, outlet[1]])
        if chd:
            flopy.mf6.ModflowGwfchd(
                gwf, stress_period_data=chd, auxiliary=["IFLOWFACE"]
            )
        if "ghb" in case and i == 0:
            cellid, head, cond, iflowface = case["ghb"]
            flopy.mf6.ModflowGwfghb(
                gwf,
                stress_period_data=[[cellid, head, cond, iflowface]],
                auxiliary=["IFLOWFACE"],
            )
        gwfs.append(gwf)

        prt = flopy.mf6.ModflowPrt(sim, modelname=mname(name, "prt", i))
        flopy.mf6.ModflowPrtdis(prt, **dis)
        flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
        releases = case.get("releases") or [case["release"]]
        points = [(cellid, *xyz) for irel, cellid, xyz in releases if irel == i]
        if points:
            flopy.mf6.ModflowPrtprp(
                prt,
                nreleasepts=len(points),
                packagedata=[(n, *point) for n, point in enumerate(points)],
                perioddata={0: ["FIRST"]},
                extend_tracking=True,
            )
        flopy.mf6.ModflowPrtoc(
            prt,
            trackcsv_filerecord=f"{prt.name}.trk.csv",
            budgetcsv_filerecord=f"{prt.name}.bud.csv",
            budget_filerecord=f"{prt.name}.cbc" if case.get("flows") else None,
            saverecord=[("BUDGET", "ALL")] if case.get("flows") else None,
        )
        flopy.mf6.ModflowGwfprt(
            sim,
            exgtype="GWF6-PRT6",
            exgmnamea=gwf.name,
            exgmnameb=prt.name,
            filename=f"{gwf.name}.gwfprt",
        )
        prts.append(prt)

    joins = case.get("joins", [(i, i + 1) for i in range(nmodels - 1)])
    for i, j in joins:
        faces = [(ends(i, r)[1], ends(j, r)[0]) for r in rows]
        flopy.mf6.ModflowGwfgwf(
            sim,
            exgtype="GWF6-GWF6",
            nexg=len(faces),
            exgmnamea=gwfs[i].name,
            exgmnameb=gwfs[j].name,
            exchangedata=[
                (
                    outlet[0],
                    case.get("gwfcell2", inlet[0]),
                    int(not vertical),
                    0.5,
                    0.5,
                    1.0,
                )
                for outlet, inlet in faces
            ],
            filename=f"{name}{i}.gwfgwf",
        )
        flopy.mf6.ModflowPrtprt(
            sim,
            exgtype="PRT6-PRT6",
            nexg=len(faces),
            exgmnamea=prts[i].name,
            exgmnameb=prts[j].name,
            gwfmodelname1=gwfs[i].name,
            gwfmodelname2=case.get("gwfmodelname2", gwfs[j].name),
            auxiliary=["IFLOWFACE1", "IFLOWFACE2"],
            boundnames=case.get("flows"),
            print_input=case.get("flows"),
            print_flows=case.get("flows"),
            save_flows=case.get("flows"),
            exchangedata=[
                (
                    outlet[0],
                    inlet[0],
                    outlet[1],
                    inlet[1],
                    *(["face1"] if case.get("flows") else []),
                )
                for outlet, inlet in faces
            ],
            filename=f"{name}{i}.prtprt",
        )

    sim.register_solution_package(ims, [g.name for g in gwfs])
    prt_names = [p.name for p in prts]
    groups = [[n] for n in prt_names] if case.get("separate_ems") else [prt_names]
    for i, group in enumerate(groups):
        ems = flopy.mf6.ModflowEms(sim, pname=f"ems{i}", filename=f"{name}{i}.ems")
        sim.register_solution_package(ems, group)
    if case.get("parallel"):
        partitions = [(m.name, i) for ms in (gwfs, prts) for i, m in enumerate(ms)]
        flopy.mf6.ModflowUtlhpc(sim, partitions=partitions)
    return sim


def check_budget(ws, name, case):
    nmodels = case.get("nmodels", 2)
    first, last = case["release"][0], case["expect"][0]
    step = 1 if last >= first else -1
    path = list(range(first, last + step, step))
    for i in range(nmodels):
        bud = pd.read_csv(ws / f"{mname(name, 'prt', i)}.bud.csv")
        dt = np.diff(bud["time"], prepend=0.0)
        mass = bud.drop(columns="time").mul(dt, axis=0)
        assert np.allclose(mass["TOTAL_IN"], mass["TOTAL_OUT"]), bud

        def total(term, way):
            cols = [c for c in mass if c.startswith(term) and c.endswith(way)]
            return mass[cols].to_numpy().sum()

        # mass enters by release or exchange, leaves by exchange or
        # termination, and none is left in storage
        assert np.isclose(total("PRP", "IN"), i == first), bud
        assert np.isclose(total("FLOW-JA-FACE", "IN"), i in path[1:]), bud
        assert np.isclose(total("FLOW-JA-FACE", "OUT"), i in path[:-1]), bud
        assert np.isclose(total("TERMINATION", "OUT"), i == last), bud
        assert np.isclose(total("STORAGE", "IN"), total("STORAGE", "OUT")), bud


def check_budget_opposed(ws, name):
    # mass out of model 1 and into model 1
    m_out, m_in = 2, 1
    for i, (mass_in, mass_out) in enumerate([(m_in, m_out), (m_out, m_in)]):
        bud = pd.read_csv(ws / f"{mname(name, 'prt', i)}.bud.csv")
        assert len(bud) == 1
        mass = bud.iloc[0] * bud["time"][0]
        assert np.isclose(mass["TOTAL_IN"], mass["TOTAL_OUT"]), bud
        for way, expected in (("IN", mass_in), ("OUT", mass_out)):
            cols = [c for c in bud if c.startswith("FLOW-JA-FACE") and c.endswith(way)]
            assert np.isclose(mass[cols].sum(), expected), bud


def check_flows(ws, name):
    # one particle crosses from cell 4 of model 1 to cell 3 of model 2
    nodes = (4, 3)
    for i, sign in enumerate((-1, 1)):
        prt = mname(name, "prt", i)
        cbc = flopy.utils.CellBudgetFile(ws / f"{prt}.cbc", precision="double")
        flows = cbc.get_data(text="FLOW-JA-FACE")
        assert len(flows) == cbc.get_nrecords() == 10
        for flow in flows:
            assert flow["node"].tolist() == [nodes[i]]
            assert flow["node2"].tolist() == [nodes[1 - i]]
        rates = [flow["q"][0] for flow in flows]
        assert np.allclose(rates, [sign] + [0] * 9)

        # last column of the first row of the first table
        lines = (ws / f"{prt}.lst").read_text().splitlines()
        tables = [j for j, ln in enumerate(lines) if "EXG PRT-PRT" in ln]
        assert len(tables) == 10
        row = next(ln for ln in lines[tables[0] :] if "(1,2," in ln).split()
        assert row[1] == f"(1,2,{2 - i})"
        assert np.isclose(float(row[2]), sign)
        assert row[3] == "FACE1"

    # exchange cells and IFLOWFACE values
    lst = (ws / f"{mname(name, 'prt', 0)}.lst").read_text()
    row = lst.split("PROCESSING EXCHANGEDATA")[1].splitlines()[2].split()
    assert row[:2] == ["(1,2,2)", "(1,2,1)"]
    assert [float(v) for v in row[2:4]] == [3, 1]
    assert row[4] == "FACE1"


def check_output(idx, test):
    name = cases[idx]
    case = CASES[name[len(simname) :]]
    ws = Path(test.workspace)
    if "error" in case:
        # messages may be wrapped over several lines. in parallel each
        # process has a list file, and the first to stop has the message
        lst = " ".join(p.read_text() for p in ws.glob("mfsim*.lst"))
        lst = " ".join(lst.split())
        assert case["error"] in lst
        return
    if case.get("retry"):
        assert "Failed solution for step" in (ws / "mfsim.lst").read_text()
    trks = []
    for i in range(case.get("nmodels", 2)):
        trk = pd.read_csv(ws / f"{mname(name, 'prt', i)}.trk.csv")
        trk["model"] = i
        trks.append(trk)
    trk = pd.concat(trks)
    terms = trk[trk.ireason == 3]
    expects = case.get("expects") or [case["expect"]]
    assert len(terms) == len(expects), terms
    if case.get("opposed"):
        terms = terms.sort_values(["model", "y"], ascending=[False, True])
    for (_, term), (imdl, xyz) in zip(terms.iterrows(), expects):
        assert term.model == imdl, terms
        for actual, expected in zip([term.x, term.y, term.z], xyz):
            if expected is not None:
                assert np.isclose(actual, expected), terms
    if case.get("opposed"):
        check_budget_opposed(ws, name)
    else:
        check_budget(ws, name, case)
    if case.get("flows"):
        check_flows(ws, name)


@pytest.mark.parametrize(
    "idx, name",
    [
        pytest.param(i, name, marks=pytest.mark.parallel if c.get("parallel") else ())
        for i, (name, c) in enumerate(zip(cases, CASES.values()))
    ],
)
def test_mf6model(idx, name, function_tmpdir, targets):
    case = CASES[name[len(simname) :]]
    test = TestFramework(
        name=name,
        workspace=function_tmpdir,
        targets=targets,
        build=lambda t: build_models(idx, t),
        check=lambda t: check_output(idx, t),
        compare=None,
        xfail="error" in case,
        parallel=case.get("parallel", False),
        ncpus=2 if case.get("parallel") else 1,
    )
    test.run()
