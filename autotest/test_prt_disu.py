"""
Tests particle tracking on DISU grids.

- Tracks and budgets match those on an equivalent DISV grid. The DISU grids
  number each cell's vertices separately and, where a cell has several
  neighbors along a side, do not list the vertices where neighbors meet.
- Grids that lack vertices, that join cells which don't touch, or in which a
  cell face is shared by several neighbors or partly covered are errors.
- With faces shared by several neighbors allowed, particles keep their
  elevation between stacked cells and each crossing is counted on the
  connection crossed.
- Particles drape and drop to the cell beneath them where a cell has several
  cells below.
- Flow assigned to a face applies to the face numbered in the input.
"""

import flopy
import numpy as np
import pandas as pd
import pytest
from prt_test_utils import check_track_data
from shapely.geometry import Polygon

porosity = 0.1


def rect(x0, x1, y0, y1):
    """Rectangle, clockwise from the upper left corner."""
    return [(x0, y1), (x1, y1), (x1, y0), (x0, y0)]


def make_disu(cells, staggered=False):
    """
    Create DISU arguments for cells given as (polygon, top, bottom).

    Cells are connected wherever they touch. Cells must be listed from
    the top down. If staggered, side by side cells are connected if their
    elevations overlap, otherwise if they are in the same position in their
    column.
    """
    polys = [Polygon(c[0]) for c in cells]
    centers = [np.array(p.centroid.coords[0]) for p in polys]
    ia, ja, ihc, cl12, hwva, angle = [], [], [], [], [], []
    for n, (pn, (vn, tn, bn)) in enumerate(zip(polys, cells)):
        conn = [(n, 0, 0.0, 0.0, 0.0)]
        for m, (pm, (_, tm, bm)) in enumerate(zip(polys, cells)):
            if m == n or pn.distance(pm) > 1e-6:
                continue
            area = pn.intersection(pm).area
            if area > 1e-6 * min(pn.area, pm.area):
                gap = bn - tm if m > n else bm - tn
                between = any(
                    pn.intersection(polys[k]).intersection(pm).area > 1e-6 * area
                    and max(bn, bm) >= cells[k][1] - 1e-9
                    and min(tn, tm) <= cells[k][2] + 1e-9
                    for k in range(min(n, m) + 1, max(n, m))
                )
                if gap >= -1e-9 and not between:
                    conn.append((m, 0, 0.5 * (tn - bn), area, 0.0))
                continue
            overlap = min(tn, tm) - max(bn, bm)
            if overlap <= 1e-9 or (not staggered and (tn, bn) != (tm, bm)):
                continue
            for a, b in zip(vn, [*vn[1:], vn[0]]):
                a, b = np.array(a), np.array(b)
                u = (b - a) / np.linalg.norm(b - a)
                normal = np.array([-u[1], u[0]])
                pts = np.array(pm.exterior.coords)
                s = [(p - a) @ u for p in pts if abs((p - a) @ normal) < 1e-6]
                if len(s) < 2:
                    continue
                length = min(max(s), np.linalg.norm(b - a)) - max(min(s), 0.0)
                if length < 1e-6:
                    continue
                cl = abs((centers[n] - a) @ normal)
                deg = np.degrees(np.arctan2(normal[1], normal[0])) % 360
                same = (tn, bn) == (tm, bm)
                conn.append((m, 1 if same else 2, cl, length, deg))
                break
        conn[1:] = sorted(conn[1:])
        ia.append(len(conn))
        for m, i, c, h, d in conn:
            ja.append(m)
            ihc.append(i)
            cl12.append(c)
            hwva.append(h)
            angle.append(d)

    vertices, cell2d = [], []
    for n, (poly, _, _) in enumerate(cells):
        iv = range(len(vertices), len(vertices) + len(poly))
        vertices.extend([i, x, y] for i, (x, y) in zip(iv, poly))
        cell2d.append([n, *centers[n], len(poly), *iv])
    return {
        "nodes": len(cells),
        "nja": len(ja),
        "nvert": len(vertices),
        "top": [c[1] for c in cells],
        "bot": [c[2] for c in cells],
        "area": [p.area for p in polys],
        "iac": ia,
        "ja": ja,
        "ihc": ihc,
        "cl12": cl12,
        "hwva": hwva,
        "angldegx": angle,
        "vertices": vertices,
        "cell2d": cell2d,
    }


def make_disv(polys, elevs):
    """Create DISV arguments for polygons and layer elevations."""
    ids, cell2d = {}, []
    for n, poly in enumerate(polys):
        iv = [ids.setdefault(tuple(np.round(p, 6)), len(ids)) for p in poly]
        center = Polygon(poly).centroid.coords[0]
        cell2d.append([n, *center, len(poly), *iv])
    return {
        "nlay": len(elevs) - 1,
        "ncpl": len(polys),
        "nvert": len(ids),
        "top": elevs[0],
        "botm": [np.full(len(polys), b) for b in elevs[1:]],
        "vertices": [[i, *p] for p, i in ids.items()],
        "cell2d": cell2d,
    }


def add_gwf(sim, dis, k33=1.0, icelltype=0, strt=10.0, newton=False, **pkgs):
    gwf = flopy.mf6.ModflowGwf(
        sim,
        modelname="gwf",
        save_flows=True,
        newtonoptions="NEWTON" if newton else None,
    )
    disclass = flopy.mf6.ModflowGwfdisu if "ja" in dis else flopy.mf6.ModflowGwfdisv
    disclass(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=strt)
    flopy.mf6.ModflowGwfnpf(
        gwf,
        k=1.0,
        k33=k33,
        icelltype=icelltype,
        save_saturation=True,
        save_specific_discharge=True,
    )
    for name, args in pkgs.items():
        getattr(flopy.mf6, f"ModflowGwf{name}")(gwf, **args)
    flopy.mf6.ModflowGwfoc(
        gwf,
        head_filerecord="gwf.hds",
        budget_filerecord="gwf.bud",
        saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
    )
    return gwf


def add_prt(sim, dis, releases, nam_options=(), **prp):
    prt = flopy.mf6.ModflowPrt(sim, modelname="prt", save_flows=True)
    disclass = flopy.mf6.ModflowPrtdisu if "ja" in dis else flopy.mf6.ModflowPrtdisv
    disclass(prt, **dis)
    flopy.mf6.ModflowPrtmip(prt, porosity=porosity)
    data = [
        (i, (c if isinstance(c, tuple) else (c,)), x, y, z)
        for i, (c, x, y, z) in enumerate(releases)
    ]
    flopy.mf6.ModflowPrtprp(
        prt,
        nreleasepts=len(data),
        packagedata=data,
        perioddata={0: ["FIRST"]},
        exit_solve_tolerance=1e-10,
        extend_tracking=True,
        **prp,
    )
    flopy.mf6.ModflowPrtoc(
        prt,
        track_filerecord="prt.trk",
        trackcsv_filerecord="prt.trk.csv",
        budget_filerecord="prt.bud",
        saverecord=[("BUDGET", "ALL")],
    )
    for option in nam_options:
        setattr(prt.name_file, option, True)
    return prt


def run(
    ws, targets, gwfdis, gwfargs, prtdis, prtargs, expect=None, files=False, jumps=False
):
    """
    Run GWF and PRT, in one simulation or two. Return the tracks. Tracks
    must be continuous in plan view unless jumps is true.
    """
    ws.mkdir(exist_ok=True)

    def new_sim(path):
        sim = flopy.mf6.MFSimulation(sim_ws=str(path), exe_name=targets["mf6"])
        flopy.mf6.ModflowTdis(sim, perioddata=[(1.0, 1, 1.0)])
        return sim

    sim = new_sim(ws)
    gwf = add_gwf(sim, gwfdis, **gwfargs)
    solver = {"outer_dvclose": 1e-9, "inner_dvclose": 1e-10, "rcloserecord": 1e-10}
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="complex", **solver)
    sim.register_solution_package(ims, [gwf.name])
    if files:
        sim.write_simulation(silent=True)
        success, buff = sim.run_simulation(silent=True, report=True)
        assert success, buff
        sim = new_sim(ws / "prt")
    prt = add_prt(sim, prtdis, **prtargs)
    ems = flopy.mf6.ModflowEms(sim, filename="prt.ems")
    sim.register_solution_package(ems, [prt.name])
    if files:
        flopy.mf6.ModflowPrtfmi(
            prt,
            packagedata=[
                ("GWFHEAD", "../gwf.hds"),
                ("GWFBUDGET", "../gwf.bud"),
                (
                    "GWFGRID",
                    f"../{gwf.name}.{'disu' if 'ja' in gwfdis else 'disv'}.grb",
                ),
            ],
        )
        ws = ws / "prt"
    else:
        flopy.mf6.ModflowGwfprt(
            sim, exgtype="GWF6-PRT6", exgmnamea="gwf", exgmnameb="prt"
        )
    sim.write_simulation(silent=True)
    success, buff = sim.run_simulation(silent=True, report=True)
    if expect is not None:
        assert not success
        assert expect in " ".join(" ".join(buff).split())
        return None
    assert success, buff
    if not jumps:
        check_track_data(ws / "prt.trk", ws / "prt.trk.hdr", ws / "prt.trk.csv")
    return pd.read_csv(ws / "prt.trk.csv", na_filter=False)


def get_flowja(ws):
    bud = flopy.utils.CellBudgetFile(ws / "prt.bud")
    return bud.get_data(text="FLOW-JA-FACE")[0].flatten()


def get_offset(dis, n, m):
    """Position of the connection from cell n to cell m."""
    i0 = int(np.sum(dis["iac"][:n]))
    return i0 + list(dis["ja"][i0 : i0 + dis["iac"][n]]).index(m)


def get_polys(kind):
    """
    Get polygons for a 500 x 300 area, with and without the vertices
    where neighbors meet partway along a cell's side.
    """
    if kind == "rect":
        polys = [
            rect(100 * j, 100 * j + 100, 200 - 100 * i, 300 - 100 * i)
            for i in range(3)
            for j in range(5)
        ]
        return polys, polys
    if kind == "skewed":
        # nonrectangular cells
        def vert(i, j):
            shift = 20 * np.sin(2.0 * i + 3.0 * j) * (0 < i < 3) * (0 < j < 5)
            return 12345.678 + 100 * j + shift, 23456.789 + 300 - 100 * i - shift

        polys = [
            [vert(i, j), vert(i, j + 1), vert(i + 1, j + 1), vert(i + 1, j)]
            for i in range(3)
            for j in range(5)
        ]
        return polys, polys

    # refined around the middle cell, by 2 or 3
    ndiv = {"quad": 2, "nested": 3}[kind]
    full, plain = [], []
    w = 100 / ndiv
    cuts = [w * k for k in range(1, ndiv)]
    for i in range(3):
        for j in range(5):
            x0, y0 = 100 * j, 200 - 100 * i
            if (i, j) == (1, 2):
                for ii in range(ndiv):
                    for jj in range(ndiv):
                        xf, yf = x0 + jj * w, y0 + (ndiv - 1 - ii) * w
                        fine = rect(xf, xf + w, yf, yf + w)
                        full.append(fine)
                        plain.append(fine)
                continue
            corners = rect(x0, x0 + 100, y0, y0 + 100)
            top = [(x0 + c, y0 + 100) for c in cuts] if (i, j) == (2, 2) else []
            right = [(x0 + 100, y0 + 100 - c) for c in cuts] if (i, j) == (1, 1) else []
            bot = [(x0 + 100 - c, y0) for c in cuts] if (i, j) == (0, 2) else []
            left = [(x0, y0 + c) for c in cuts] if (i, j) == (1, 3) else []
            full.append(
                [corners[0], *top, corners[1], *right, corners[2], *bot, corners[3]]
                + left
            )
            plain.append(corners)
    return full, plain


@pytest.mark.parametrize("files", [False, True], ids=["exg", "fmi"])
@pytest.mark.parametrize("kind", ["rect", "skewed", "quad", "nested"])
def test_same_as_disv(function_tmpdir, targets, kind, files):
    full, plain = get_polys(kind)
    elevs = [30.0, 20.0, 12.0, 0.0]
    nlay, ncpl = 3, len(full)
    disv = make_disv(full, elevs)
    cells = [(p, elevs[k], elevs[k + 1]) for k in range(nlay) for p in plain]
    disu = make_disu(cells)

    centers = np.array([Polygon(p).centroid.coords[0] for p in full])
    west = centers[:, 0] < centers[:, 0].min() + 50
    east = centers[:, 0] > centers[:, 0].max() - 50
    releases = [
        (k, c, *(centers[c] + np.array([dx, dy])), z)
        for k, z in enumerate([25.0, 15.0, 5.0])
        for c in np.where(west)[0]
        for dx, dy in [(-20.0, 17.0), (3.0, -29.0)]
    ]

    tracks = []
    for name, dis, node in [
        ("disv", disv, lambda k, c: (k, int(c))),
        ("disu", disu, lambda k, c: (int(k * ncpl + c),)),
    ]:
        # flow is from the west to the bottom of the east side, with a
        # water table in the top layer
        chd = [[node(k, c), 28.0] for k in range(nlay) for c in np.where(west)[0]]
        chd += [[node(2, c), 22.0] for c in np.where(east)[0]]
        rch = [[node(0, c), 0.001] for c in range(ncpl)]
        gwfargs = {
            "k33": 0.3,
            "icelltype": 1,
            "strt": 28.0,
            "chd": {"stress_period_data": chd},
            "rch": {"stress_period_data": rch},
        }
        prtargs = {"releases": [(node(k, c), x, y, z) for k, c, x, y, z in releases]}
        tracks.append(
            run(
                function_tmpdir / name, targets, dis, gwfargs, dis, prtargs, files=files
            )
        )

    disv_trk, disu_trk = tracks
    assert len(disv_trk) == len(disu_trk)
    assert disv_trk.icell.nunique() > 10
    assert (disu_trk.ilay == 1).all()
    for col in ["icell", "irpt", "istatus", "ireason"]:
        assert np.array_equal(disv_trk[col], disu_trk[col]), col
    for col in ["x", "y", "z", "t"]:
        assert np.allclose(disv_trk[col], disu_trk[col], rtol=1e-6, atol=1e-4), col


def column_cells(nfine=2):
    """
    Three columns, the middle one divided vertically.
    """
    dz = 10.0 / nfine
    cells = [(rect(0, 10, 0, 10), 10.0, 0.0)]
    cells += [
        (rect(10, 20, 0, 10), 10.0 - k * dz, 10.0 - (k + 1) * dz) for k in range(nfine)
    ]
    return [*cells, (rect(20, 30, 0, 10), 10.0, 0.0)]


def plan_cells():
    """A cell above four cells, two by two."""
    fine = [
        rect(5 * j, 5 * j + 5, 5 - 5 * i, 10 - 5 * i) for i in (0, 1) for j in (0, 1)
    ]
    return [(rect(0, 10, 0, 10), 10.0, 5.0)] + [(p, 5.0, 0.0) for p in fine]


def drop_vertices(dis):
    return {k: v for k, v in dis.items() if k not in ("nvert", "vertices", "cell2d")}


def get_error_case(kind):
    """Get a DISU grid that PRT rejects, and the error."""
    pair = [(rect(0, 10, 0, 10), 10.0, 0.0), (rect(10, 20, 0, 10), 10.0, 0.0)]
    shared = "PRT does not support DISU grids in which a cell face is shared"
    unmatched = "PRT requires each connection in a DISU grid to match a cell face"
    if kind == "no_vertices":
        return drop_vertices(make_disu(pair)), "PRT requires the VERTICES and CELL2D"
    if kind == "apart":
        dis = make_disu(pair)
        dis["vertices"] = [
            [i, x + (1.0 if i >= 4 else 0.0), y] for i, x, y in dis["vertices"]
        ]
        return dis, f"{unmatched}."
    if kind == "not_above":
        dis = make_disu(pair)
        dis["ihc"] = [0] * dis["nja"]
        dis["top"], dis["bot"] = [10.0, 5.0], [5.0, 0.0]
        return dis, f"{unmatched}."
    if kind == "stacked":
        return make_disu(column_cells(), staggered=True), shared
    if kind == "side_by_side":
        return make_disu(plan_cells()), shared
    if kind == "part_height":
        cells = [pair[0], (pair[1][0], 6.0, 0.0)]
        return make_disu(cells, staggered=True), shared
    if kind == "part_area":
        return make_disu(plan_cells()[:2]), shared


@pytest.mark.parametrize(
    "kind",
    [
        "no_vertices",
        "apart",
        "not_above",
        "stacked",
        "side_by_side",
        "part_height",
        "part_area",
    ],
)
def test_grid_errors(function_tmpdir, targets, kind):
    dis, err = get_error_case(kind)
    chd = {"stress_period_data": [[(0,), 10.0], [(dis["nodes"] - 1,), 9.0]]}
    run(
        function_tmpdir,
        targets,
        dis,
        {"chd": chd},
        dis,
        {"releases": [(0, 5.0, 5.0, 7.0)]},
        expect=err,
    )


@pytest.mark.developmode
@pytest.mark.parametrize("nfine", [2, 5])
def test_stacked_uniform_flow(function_tmpdir, targets, nfine):
    """
    Horizontal, uniform flow through a column divided vertically. Flow per
    unit area is the same everywhere, so summing flows is exact.
    """
    dis = make_disu(column_cells(nfine), staggered=True)
    last = dis["nodes"] - 1
    q = 5.0
    wel = {"stress_period_data": [[(0,), q, 4]], "auxiliary": ["iflowface"]}
    chd = {"stress_period_data": [[(last,), 10.0, 2]], "auxiliary": ["iflowface"]}
    zs = [0.7, 2.3, 4.4, 5.6, 8.8, 9.7]
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {"wel": wel, "chd": chd},
        dis,
        {
            "releases": [(0, 2.0, 5.0, z) for z in zs],
            "nam_options": ["dev_sum_face_flows"],
        },
    )
    velocity = q / 100.0 / porosity
    fine = [1 + int((10.0 - z) // (10.0 / nfine)) for z in zs]
    for irpt, z in enumerate(zs):
        t = trk[trk.irpt == irpt + 1]
        assert np.allclose(t.z, z)
        assert np.allclose(t.y, 5.0)
        assert np.allclose(t.x, 2.0 + velocity * t.t)
        assert np.isclose(t.x.max(), 30.0)
        assert t.icell.drop_duplicates().tolist() == [1, fine[irpt] + 1, last + 1]

    flowja = get_flowja(function_tmpdir)
    for n in range(1, last):
        count = fine.count(n)
        assert flowja[get_offset(dis, 0, n)] == -count
        assert flowja[get_offset(dis, n, 0)] == count
        assert flowja[get_offset(dis, n, last)] == -count


@pytest.mark.developmode
def test_vertical_flow_to_several_cells(function_tmpdir, targets):
    """
    Downward flow from one cell to four. Each particle enters the cell
    beneath it.
    """
    dis = make_disu(plan_cells())
    rch = {"stress_period_data": [[(0,), 0.01, -1]], "auxiliary": ["iflowface"]}
    chd = {
        "stress_period_data": [[(n,), 10.0, -2] for n in range(1, 5)],
        "auxiliary": ["iflowface"],
    }
    points = [(2.0, 8.0), (8.0, 8.0), (2.0, 2.0), (8.0, 2.0)]
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {"rch": rch, "chd": chd},
        dis,
        {
            "releases": [(0, x, y, 9.0) for x, y in points],
            "nam_options": ["dev_sum_face_flows"],
        },
    )
    for irpt, (x, y) in enumerate(points):
        t = trk[trk.irpt == irpt + 1]
        assert np.allclose(t.x, x)
        assert np.allclose(t.y, y)
        assert np.isclose(t.z.min(), 0.0)
        assert np.isclose(t.t.max(), 9.0 * porosity / 0.01)
        assert t.icell.drop_duplicates().tolist() == [1, irpt + 2]


@pytest.mark.developmode
@pytest.mark.parametrize("nfine", [1, 12])
def test_inflow_and_outflow_through_one_face(function_tmpdir, targets, nfine):
    """
    A cell above some cells that take water and some that supply more than
    is recharged. Particles only enter cells that take water. A particle
    above a cell that supplies water moves to the nearest that takes it.
    With many cells below, the cell has more than 127 connections.
    """
    w = 10.0 / (2 * nfine)
    fine = [
        rect(w * j, w * j + w, 10 - w * i - w, 10 - w * i)
        for i in range(2 * nfine)
        for j in range(2 * nfine)
    ]
    cells = [(rect(0, 10, 0, 10), 10.0, 5.0)] + [(p, 5.0, 0.0) for p in fine]
    dis = make_disu(cells)
    west = [n + 1 for n, p in enumerate(fine) if p[0][0] < 5.0 - 1e-6]
    east = [n + 1 for n, p in enumerate(fine) if p[0][0] > 5.0 - 1e-6]
    if nfine > 1:
        assert dis["iac"][0] > 128
    chd = [[(n,), 5.5] for n in west] + [[(n,), 8.0] for n in east]
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {
            "rch": {"stress_period_data": [[(0,), 0.2]]},
            "chd": {"stress_period_data": chd},
        },
        dis,
        {
            "releases": [(0, x, 3.0, 7.0) for x in (1.0, 4.0, 6.0, 9.0)],
            "nam_options": ["dev_sum_face_flows"],
        },
        jumps=True,
    )
    bud = flopy.utils.CellBudgetFile(function_tmpdir / "gwf.bud")
    flowja = bud.get_data(text="FLOW-JA-FACE")[0].flatten()
    assert all(flowja[get_offset(dis, 0, n)] < 0 for n in west)
    assert all(flowja[get_offset(dis, 0, n)] > 0 for n in east)
    entered = set(trk.icell) - {1}
    assert entered
    assert entered <= {n + 1 for n in west}


@pytest.mark.developmode
@pytest.mark.parametrize("drape", [False, True], ids=["drop", "drape"])
def test_dry_cells(function_tmpdir, targets, drape):
    """
    A dry cell above four cells. Particles go to the cell beneath them,
    by dropping through the dry cell or by draping if it's inactive.
    """
    dis = make_disu(plan_cells())
    chd = {
        "stress_period_data": [[(n,), h] for n, h in zip((1, 2, 3, 4), (4, 3, 4, 3))]
    }
    points = [(2.0, 8.0), (8.0, 8.0), (2.0, 2.0), (8.0, 2.0)]
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {"chd": chd, "icelltype": 1, "strt": 4.0, "newton": not drape},
        dis,
        {
            "releases": [(0, x, y, 9.0) for x, y in points],
            "nam_options": ["dev_sum_face_flows"],
            "drape": drape,
        },
    )
    for irpt in range(4):
        cells = trk[trk.irpt == irpt + 1].icell.drop_duplicates().tolist()
        assert cells[0 if drape else 1] == irpt + 2


def test_dry_cell_with_none_below(function_tmpdir, targets):
    """A particle in a dry cell with no cell below terminates at the bottom."""
    dis = make_disu(
        [(rect(0, 10, 0, 10), 10.0, 5.0), (rect(10, 20, 0, 10), 10.0, 0.0)],
        staggered=True,
    )
    dis["ihc"] = [min(i, 1) for i in dis["ihc"]]
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {
            "chd": {"stress_period_data": [[(1,), 3.0]]},
            "icelltype": 1,
            "strt": 3.0,
            "newton": True,
        },
        dis,
        {"releases": [(0, 5.0, 5.0, 9.0)]},
    )
    end = trk.iloc[-1]
    assert (end.icell, end.istatus, end.z) == (1, 5, 5.0)


@pytest.mark.parametrize("flowface", [1, 2, 3, 4])
def test_iflowface_with_divided_side(function_tmpdir, targets, flowface):
    """
    A cell with two neighbors along its west side and outflow assigned to
    one of its faces, by the face's number in the input.
    """
    cells = [
        (rect(0, 5, 5, 10), 10.0, 0.0),
        (rect(0, 5, 0, 5), 10.0, 0.0),
        # clockwise from the lower left corner, so side 1 is divided
        ([(5, 0), (5, 10), (15, 10), (15, 0)], 10.0, 0.0),
    ]
    dis = make_disu(cells)
    wel = {
        "stress_period_data": [[(0,), 3.0, 0], [(1,), 1.0, 0], [(2,), -4.0, flowface]],
        "auxiliary": ["iflowface"],
    }
    # a head is needed for a solution, but there's no flow to it
    chd = {"stress_period_data": [[(0,), 10.0, 0]], "auxiliary": ["iflowface"]}
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {"wel": wel, "chd": chd},
        dis,
        {"releases": [(2, 7.0, 4.0, 5.0), (2, 7.0, 6.0, 5.0)]},
    )
    end = trk[trk.ireason == 3]
    assert len(end) == 2
    assert (end.istatus == 2).all()
    col, val = {1: ("x", 5.0), 2: ("y", 10.0), 3: ("x", 15.0), 4: ("y", 0.0)}[flowface]
    assert np.allclose(end[col], val)
    if flowface == 1:
        # outflow is the same along the side, inflow is larger at the north end
        assert (end.y < 5.0).all()


def test_vertical_gap(function_tmpdir, targets):
    """A particle crosses a gap between vertically connected cells."""
    cells = [(rect(0, 10, 0, 10), 10.0, 5.0), (rect(0, 10, 0, 10), 4.0, 0.0)]
    dis = make_disu(cells)
    trk = run(
        function_tmpdir,
        targets,
        dis,
        {
            "rch": {
                "stress_period_data": [[(0,), 0.01, -1]],
                "auxiliary": ["iflowface"],
            },
            "chd": {
                "stress_period_data": [[(1,), 10.0, -2]],
                "auxiliary": ["iflowface"],
            },
        },
        dis,
        {"releases": [(0, 5.0, 5.0, 9.0)]},
    )
    assert trk.icell.drop_duplicates().tolist() == [1, 2]
    assert trk[trk.icell == 2].z.max() <= 4.0
    assert np.isclose(trk.t.max(), 8.0 * porosity / 0.01)
