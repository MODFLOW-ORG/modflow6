import os

import flopy
import matplotlib as mpl
import numpy as np
from flopy.utils.gridutil import get_disv_kwargs

DEFAULT_EXIT_SOLVE_TOL = 1e-5


def all_equal(series, val):
    a = series.to_numpy()
    return a[0] == val and (a[0] == a).all()


class HorizontalCase:
    nlay = 1
    nrow = 1
    ncol = 10
    top = 1
    botm = [0.0]
    nper = 1
    perlen = 1.0
    nstp = 1
    tsmult = 1.0
    porosity = 0.1
    releasepts_mp7 = [
        # node number, localx, localy, localz
        (0, float(f"0.{i + 1}"), float(f"0.{i + 1}"), 0.5)
        for i in range(9)
    ]
    releasepts_prt = [
        # particle index, k, i, j, x, y, z
        [i, 0, 0, 0, float(f"0.{i + 1}"), float(f"9.{i + 1}"), 0.5]
        for i in range(9)
    ]

    @staticmethod
    def add_grid(model, disv=False):
        """
        Add a DIS package to the model, or a DISV package with the same cells.
        """
        nlay, nrow, ncol = HorizontalCase.nlay, HorizontalCase.nrow, HorizontalCase.ncol
        if disv:
            gridprops = get_disv_kwargs(
                nlay, nrow, ncol, 1.0, 1.0, HorizontalCase.top, HorizontalCase.botm
            )
            flopy.mf6.ModflowGwfdisv(model, pname="disv", **gridprops)
        else:
            flopy.mf6.ModflowGwfdis(model, pname="dis", nlay=nlay, nrow=nrow, ncol=ncol)

    @staticmethod
    def get_gwf_sim(name, ws, mf6, disv=False) -> flopy.mf6.MFSimulation:
        """
        Simple GWF simulation on a simple horizontal line grid.
        """

        # create simulation
        sim = flopy.mf6.MFSimulation(
            sim_name=name,
            exe_name=mf6,
            version="mf6",
            sim_ws=ws,
        )

        # create tdis package
        flopy.mf6.modflow.mftdis.ModflowTdis(
            sim,
            pname="tdis",
            time_units="DAYS",
            nper=HorizontalCase.nper,
            perioddata=[
                (
                    HorizontalCase.perlen,
                    HorizontalCase.nstp,
                    HorizontalCase.tsmult,
                )
            ],
        )

        # create gwf model
        gwfname = f"{name}_gwf"
        gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname, save_flows=True)

        # create gwf discretization
        HorizontalCase.add_grid(gwf, disv)

        # create gwf initial conditions package
        flopy.mf6.modflow.mfgwfic.ModflowGwfic(gwf, pname="ic")

        # create gwf node property flow package
        flopy.mf6.modflow.mfgwfnpf.ModflowGwfnpf(
            gwf,
            pname="npf",
            save_saturation=True,
            save_specific_discharge=True,
        )

        # create gwf chd package
        first, last = ((0, 0), (0, 9)) if disv else ((0, 0, 0), (0, 0, 9))
        spd = {
            0: [[first, 1.0, 1.0], [last, 0.0, 0.0]],
            1: [[first, 0.0, 0.0], [last, 1.0, 2.0]],
        }
        chd = flopy.mf6.ModflowGwfchd(
            gwf,
            pname="CHD-1",
            stress_period_data=spd,
            auxiliary=["concentration"],
        )

        # create gwf output control package
        # output file names
        gwf_budget_file = f"{gwfname}.bud"
        gwf_head_file = f"{gwfname}.hds"
        oc = flopy.mf6.ModflowGwfoc(
            gwf,
            budget_filerecord=gwf_budget_file,
            head_filerecord=gwf_head_file,
            saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        )

        # create iterative model solution for gwf model
        ims = flopy.mf6.ModflowIms(sim)

        return sim


class FlopyReadmeCase:
    nlay = 1
    nrow = 10
    ncol = 10
    top = 1.0
    botm = [0.0]
    nper = 1
    perlen = 1.0
    nstp = 1
    tsmult = 1.0
    porosity = 0.1
    releasepts_mp7 = [
        # node number, localx, localy, localz
        (0, float(f"0.{i + 1}"), float(f"0.{i + 1}"), 0.5)
        for i in range(9)
    ]
    releasepts_prt = [
        # particle index, k, i, j, x, y, z
        [i, 0, 0, 0, float(f"0.{i + 1}"), float(f"9.{i + 1}"), 0.5]
        for i in range(9)
    ]

    @staticmethod
    def get_gwf_sim(name, ws, mf6) -> flopy.mf6.MFSimulation:
        """
        Simple GWF simulation for use/modification by PRT tests
        """

        # create simulation
        sim = flopy.mf6.MFSimulation(
            sim_name=name,
            exe_name=mf6,
            version="mf6",
            sim_ws=ws,
        )

        # create tdis package
        flopy.mf6.modflow.mftdis.ModflowTdis(
            sim,
            pname="tdis",
            time_units="DAYS",
            nper=FlopyReadmeCase.nper,
            perioddata=[
                (
                    FlopyReadmeCase.perlen,
                    FlopyReadmeCase.nstp,
                    FlopyReadmeCase.tsmult,
                )
            ],
        )

        # create gwf model
        gwfname = f"{name}_gwf"
        gwf = flopy.mf6.ModflowGwf(sim, modelname=gwfname, save_flows=True)

        # create gwf discretization
        flopy.mf6.modflow.mfgwfdis.ModflowGwfdis(
            gwf,
            pname="dis",
            nlay=FlopyReadmeCase.nlay,
            nrow=FlopyReadmeCase.nrow,
            ncol=FlopyReadmeCase.ncol,
            top=FlopyReadmeCase.top,
            botm=FlopyReadmeCase.botm,
        )

        # create gwf initial conditions package
        flopy.mf6.modflow.mfgwfic.ModflowGwfic(gwf, pname="ic")

        # create gwf node property flow package
        flopy.mf6.modflow.mfgwfnpf.ModflowGwfnpf(
            gwf,
            pname="npf",
            save_flows=True,
            save_saturation=True,
            save_specific_discharge=True,
        )

        # create gwf chd package
        spd = {
            0: [[(0, 0, 0), 1.0, 1.0], [(0, 9, 9), 0.0, 0.0]],
            1: [[(0, 0, 0), 0.0, 0.0], [(0, 9, 9), 1.0, 2.0]],
        }
        chd = flopy.mf6.ModflowGwfchd(
            gwf,
            pname="CHD-1",
            stress_period_data=spd,
            auxiliary=["concentration"],
            save_flows=True,
        )

        # create gwf output control package
        # output file names
        gwf_budget_file = f"{gwfname}.bud"
        gwf_head_file = f"{gwfname}.hds"
        oc = flopy.mf6.ModflowGwfoc(
            gwf,
            budget_filerecord=gwf_budget_file,
            head_filerecord=gwf_head_file,
            saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")],
        )

        # create iterative model solution for gwf model
        ims = flopy.mf6.ModflowIms(sim)

        return sim

    @staticmethod
    def get_prt_sim(
        name,
        ws,
        mf6,
        nstp,
        releasetimes,
        extend_tracking=False,
        perioddata=None,
        perlens=None,
        releasepts=None,
        **prp_kwargs,
    ) -> flopy.mf6.MFSimulation:
        """
        GWF simulation with an exchange-coupled PRT model releasing
        particles at the given times, and with the given PRP period
        data if any, with a CSV track file. Optionally, give a list
        of stress period lengths (default one period of length
        `perlen`), a subset of release points (default all), and
        additional PRP options.
        """

        sim = FlopyReadmeCase.get_gwf_sim(name, ws, mf6)
        perlens = perlens or [FlopyReadmeCase.perlen]
        sim.tdis.nper = len(perlens)
        sim.tdis.perioddata = [(p, nstp, FlopyReadmeCase.tsmult) for p in perlens]
        releasepts = releasepts or FlopyReadmeCase.releasepts_prt

        # create prt model
        prt_name = get_model_name(name, "prt")
        prt = flopy.mf6.ModflowPrt(sim, modelname=prt_name)
        flopy.mf6.ModflowGwfdis(
            prt,
            nlay=FlopyReadmeCase.nlay,
            nrow=FlopyReadmeCase.nrow,
            ncol=FlopyReadmeCase.ncol,
        )
        flopy.mf6.ModflowPrtmip(prt, porosity=FlopyReadmeCase.porosity)
        flopy.mf6.ModflowPrtprp(
            prt,
            pname="prp1",
            nreleasepts=len(releasepts),
            packagedata=releasepts,
            nreleasetimes=len(releasetimes),
            releasetimes=[[t] for t in releasetimes] if releasetimes else None,
            extend_tracking=extend_tracking,
            perioddata=perioddata,
            **prp_kwargs,
        )
        flopy.mf6.ModflowPrtoc(prt, trackcsv_filerecord=[f"{prt_name}.trk.csv"])

        # couple to gwf, solve separately
        flopy.mf6.ModflowGwfprt(
            sim,
            exgtype="GWF6-PRT6",
            exgmnamea=get_model_name(name, "gwf"),
            exgmnameb=prt_name,
        )
        ems = flopy.mf6.ModflowEms(sim, filename=f"{prt_name}.ems")
        sim.register_solution_package(ems, [prt.name])
        return sim


def check_track_data(
    track_bin: os.PathLike,
    track_hdr: os.PathLike,
    track_csv: os.PathLike,
):
    """Check that binary and CSV track files are equal."""

    # get dtype from ascii header file
    dt = get_track_dtype(track_hdr)

    # read output files
    data_bin = np.fromfile(track_bin, dtype=dt)
    data_csv = np.genfromtxt(track_csv, dtype=dt, delimiter=",", names=True)
    if len(data_csv.shape) == 0:
        # https://stackoverflow.com/a/24943993/6514033
        data_csv = np.array([data_csv])

    # check shape
    assert data_bin.shape == data_csv.shape, (
        "Binary and CSV track data shapes do not match: "
        f"{data_bin.shape} != {data_csv.shape}"
    )

    # check each column separately to avoid TypeError:
    # The DType <class 'numpy._FloatAbstractDType'> could not be promoted by <class 'numpy.dtype[void]'>  # noqa
    for k in data_bin.dtype.names:
        if k == "name":
            continue
        assert np.allclose(data_bin[k], data_csv[k], equal_nan=True)

    # make sure columns have values in the expected range
    assert all(data_bin["iprp"] >= 1)
    assert all(data_bin["irpt"] >= 1)
    assert all(data_bin["kper"] >= 1)
    assert all(data_bin["kstp"] >= 1)
    assert all(data_bin["ilay"] >= 1)
    assert all(data_bin["icell"] >= 1)
    assert all(data_bin["istatus"] >= 0)
    assert all(data_bin["ireason"] >= 0)

    # pathlines must be spatially continuous
    check_track_continuity(data_bin)


def check_track_continuity(track, atol=1e-4, rtol=1e-6):
    """
    Assert that particle pathlines are laterally continuous: a particle
    may not occupy two different (x, y) positions at the same time.

    Only x and y are checked: a particle can legitimately move in z at a
    single instant (DRAPE / dry-tracking drop to the water table).

    Parameters
    ----------
    track : path-like or pandas.DataFrame or numpy.ndarray
        Track data as a CSV path, DataFrame, or structured array. Must
        provide t, x, y and whatever of imdl, iprp, irpt, trelease is
        available to group rows by particle.
    atol, rtol : float
        A lateral move counts as a discontinuity when it exceeds
        ``atol + rtol * max|coordinate|`` (the relative term absorbs the
        limited precision of the track file at large coordinates).
    """

    if isinstance(track, (str, os.PathLike)):
        data = np.genfromtxt(
            track, dtype=None, delimiter=",", names=True, encoding=None
        )
    elif hasattr(track, "to_records"):
        data = track.to_records(index=False)
    else:
        data = track
    data = np.atleast_1d(data)
    if len(data) < 2:
        return

    names = data.dtype.names
    key_cols = [c for c in ("imdl", "iprp", "irpt", "trelease") if c in names]

    # sort by particle
    order = (
        np.lexsort([data[c] for c in reversed(key_cols)])
        if key_cols
        else np.arange(len(data))
    )
    d = data[order]

    scale = max(np.abs(d["x"]).max(), np.abs(d["y"]).max(), 1.0)
    tol = atol + rtol * scale

    same_particle = np.ones(len(d), dtype=bool)
    for c in key_cols:
        same_particle[1:] &= d[c][1:] == d[c][:-1]
    same_time = np.abs(np.diff(d["t"])) <= tol
    moved = np.hypot(np.diff(d["x"]), np.diff(d["y"])) > tol

    bad = np.zeros(len(d), dtype=bool)
    bad[1:] = same_particle[1:] & same_time & moved
    if not bad.any():
        return

    lines = ["Discontinuous pathline(s): particle in two places at one time"]
    for j in np.where(bad)[0]:
        prev, cur = d[j - 1], d[j]
        key = ", ".join(f"{c}={cur[c]}" for c in key_cols)
        lines.append(
            f"  [{key}] t={cur['t']:.6g}: "
            f"({prev['x']:.4f}, {prev['y']:.4f}) -> "
            f"({cur['x']:.4f}, {cur['y']:.4f})"
        )
    raise AssertionError("\n".join(lines))


def check_budget_data(lst: os.PathLike, perlen=1, nper=1, nstp=1):
    # load PRT model's list file
    mflist = flopy.utils.mflistfile.ListBudget(
        lst, budgetkey="MASS BUDGET FOR ENTIRE MODEL"
    )
    names = mflist.get_record_names()
    entries = mflist.entries

    # check timesteps
    inc = mflist.get_incremental()
    v = inc["totim"][-1]
    exp = float(perlen * nper)
    assert v == exp, f"Last time should be {exp}, found {v}"

    # entries should be a subset of names
    assert all(e in names for e in entries)

    expected_entries = [
        "PRP_IN",
        "PRP_OUT",
    ]
    assert all(en in names for en in expected_entries)

    # mass budget should balance at every time step: a nonzero
    # PERCENT_DISCREPANCY means particle mass is being lost or
    # double-counted somewhere
    percent_discrepancy = inc["PERCENT_DISCREPANCY"]
    assert np.allclose(percent_discrepancy, 0.0, atol=1e-6), (
        f"Mass budget does not balance; PERCENT_DISCREPANCY={percent_discrepancy}"
    )


def get_model_name(name, mdl):
    return f"{name}_{mdl}"


def get_track_dtype(path: os.PathLike):
    """Read a numpy dtype describing particle track
    data format from the ascii track header file."""

    hdr_lns = open(path).readlines()
    hdr_lns_spl = [[ll.strip() for ll in l.split(",")] for l in hdr_lns]
    return np.dtype(list(zip(hdr_lns_spl[0], hdr_lns_spl[1])))


def get_ireason_code(output_event):
    """
    Map output event to PRT ireason code specifying
    the reason a particle track datum was recorded.
    """

    return (
        0
        if output_event == "RELEASE"
        else (
            1
            if output_event == "EXITFEAT"
            else (
                2
                if output_event == "TIMESTEP"
                else (
                    3
                    if output_event == "TERMINATE"
                    else 4
                    if output_event == "WEAKSINK"
                    else -1
                )
            )
        )
    )


def get_partdata(grid, rpts):
    """
    Make a flopy.modpath.ParticleData from the given grid and release points.
    """

    if grid.grid_type == "structured":
        return flopy.modpath.ParticleData(
            partlocs=[grid.get_lrc(p[0])[0] for p in rpts],
            structured=True,
            localx=[p[1] for p in rpts],
            localy=[p[2] for p in rpts],
            localz=[p[3] for p in rpts],
            timeoffset=0,
            drape=0,
        )
    else:
        return flopy.modpath.ParticleData(
            partlocs=[p[0] for p in rpts],
            structured=False,
            localx=[p[1] for p in rpts],
            localy=[p[2] for p in rpts],
            localz=[p[3] for p in rpts],
            timeoffset=0,
            drape=0,
        )


def has_default_boundnames(data):
    name = [int(n.partition("0")[2]) for n in data["name"].to_numpy()]
    irpt = data["irpt"].to_numpy()
    return np.array_equal(name, irpt)


def plot_nodes_and_vertices(
    gwf, mg, ibd, ncpl, ax, xmin=None, xmax=None, ymin=None, ymax=None
):
    """
    Plot cell nodes and vertices (and IDs) on a zoomed inset
    """

    ax.set_aspect("equal")
    xlim = False
    ylim = False
    if xmin is not None and xmax is not None:
        ax.set_xlim([xmin, xmax])
        xlim = True
    if ymin is not None and ymax is not None:
        ax.set_ylim([ymin, ymax])
        ylim = True

    # create map view plot
    pmv = flopy.plot.PlotMapView(gwf, ax=ax)
    v = pmv.plot_grid(lw=0.5, edgecolor="black")
    t = ax.set_title("Node and vertex indices (one-based)\n", fontsize=14)
    ax.set_xlim([xmin, xmax])
    ax.set_ylim([ymin, ymax])

    # plot vertices
    verts = mg.verts
    ax.plot(verts[:, 0], verts[:, 1], "bo", alpha=0.5)
    for i in range(ncpl):
        x, y = verts[i, 0], verts[i, 1]
        ax.annotate(str(i + 1), verts[i, :], color="b", alpha=0.5)

    # plot nodes
    xc, yc = mg.get_xcellcenters_for_layer(0), mg.get_ycellcenters_for_layer(0)
    if mg.grid_type == "structured":
        ids = mg.get_lrc(range(mg.ncpl))
        for _, i, j in ids:
            x, y = xc[i], yc[i]
            ax.plot(x, y, "o", color="grey", alpha=0.5)
            ax.annotate(f"{i + 1}, {j + 1}", (x, y), color="grey", alpha=0.5)
    else:
        for i in range(mg.ncpl):
            x, y = xc[i], yc[i]
            ax.plot(x, y, "o", color="grey", alpha=0.5)
            ax.annotate(str(i + 1), (x, y), color="grey", alpha=0.5)

    # create legend
    ax.legend(
        handles=[
            mpl.patches.Patch(color="blue", label="vertex"),
            mpl.patches.Patch(color="grey", label="node"),
        ],
        loc="upper left",
    )


def compare_snapshots(name, actual_data, snapshot_dir, output_dir, idx=None):
    """
    Compare actual data with snapshot and show detailed differences.

    Parameters
    ----------
    name : str
        Test case name
    actual_data : pd.DataFrame
        Actual data to compare
    snapshot_dir : Path
        Directory containing snapshot files
    output_dir : Path
        Directory to save comparison outputs
    idx : int, optional
        Index for parametrized tests (e.g., when parametrized by idx and name)

    Returns
    -------
    bool
        True if snapshot matches, False otherwise
    """

    import pandas as pd

    # Construct test identifier for display
    test_id = f"{idx}-{name}" if idx is not None else name

    print(f"\n{'=' * 80}")
    print(f"Snapshot comparison for test case: {test_id}")
    print(f"{'=' * 80}")

    # Read the snapshot file directly (syrupy stores as .npy files)
    # Format: test_mf6model[name].npy or test_mf6model[idx-name].npy
    snapshot_filename = f"test_mf6model[{test_id}].npy"
    snapshot_file = snapshot_dir / snapshot_filename

    if not snapshot_file.exists():
        print(f"Snapshot file not found: {snapshot_file}")
        print("This appears to be a new test case.")
        return False

    try:
        expected_records = np.load(snapshot_file, allow_pickle=True)
        print(f"Loaded snapshot from: {snapshot_file}")
    except Exception as e:
        print(f"Error loading snapshot: {e}")
        return False

    # Convert to DataFrame for comparison
    expected_data = pd.DataFrame(expected_records)

    print("\nData dimensions:")
    print(
        f"  Expected: {len(expected_data)} rows, {len(expected_data.columns)} columns"
    )
    print(f"  Actual:   {len(actual_data)} rows, {len(actual_data.columns)} columns")

    if len(expected_data) != len(actual_data):
        # Different number of rows
        print("\nDifferent number of records!")
        print("\nExpected summary:")
        if "kper" in expected_data.columns:
            print(f"  Unique kper: {sorted(expected_data['kper'].unique())}")
        if "kstp" in expected_data.columns:
            print(f"  Unique kstp: {sorted(expected_data['kstp'].unique())}")
        print("\nActual summary:")
        if "kper" in actual_data.columns:
            print(f"  Unique kper: {sorted(actual_data['kper'].unique())}")
        if "kstp" in actual_data.columns:
            print(f"  Unique kstp: {sorted(actual_data['kstp'].unique())}")

        # Save both for manual inspection
        expected_csv = output_dir / f"{test_id}_expected_pathlines.csv"
        actual_csv = output_dir / f"{test_id}_actual_pathlines.csv"
        expected_data.to_csv(expected_csv, index=False)
        actual_data.to_csv(actual_csv, index=False)
        print(f"\nExpected data saved to: {expected_csv}")
        print(f"Actual data saved to: {actual_csv}")
        print(f"{'=' * 80}\n")
        return False

    # Same number of rows - can do direct comparison
    print(f"\n{'─' * 80}")
    print("DIFFERENCES (showing only changed values):")
    print(f"{'─' * 80}")

    # Use pandas compare to show differences
    # This will show 'self' (actual) vs 'other' (expected)
    diff = actual_data.compare(expected_data, keep_equal=False)

    if not diff.empty:
        print(f"\nFound differences in {len(diff)} rows:\n")
        # Show with better formatting
        import pandas as pd

        with pd.option_context(
            "display.max_rows", None, "display.max_columns", None, "display.width", None
        ):
            print(diff.to_string())

        # Also show which columns changed
        changed_cols = set()
        for col in diff.columns:
            if isinstance(col, tuple):
                changed_cols.add(col[0])
            else:
                changed_cols.add(col)
        print(f"\nColumns with changes: {sorted(changed_cols)}")

        # For key columns, show summary of changes
        for key_col in ["kper", "kstp", "ireason"]:
            if key_col in changed_cols:
                if (key_col, "self") in diff.columns:
                    old_vals = diff[(key_col, "other")].dropna()
                    new_vals = diff[(key_col, "self")].dropna()
                    print(f"\n{key_col} changes:")
                    print(f"  Old values: {sorted(old_vals.unique())}")
                    print(f"  New values: {sorted(new_vals.unique())}")

        # Save comparison to CSV
        diff_csv = output_dir / f"{test_id}_differences.csv"
        diff.to_csv(diff_csv)
        actual_csv = output_dir / f"{test_id}_actual_pathlines.csv"
        actual_data.to_csv(actual_csv, index=False)
        print(f"\nDifferences saved to: {diff_csv}")
        print(f"Actual data saved to: {actual_csv}")
        print(f"{'=' * 80}\n")
        return False
    else:
        print("All values match!")
        print(f"{'=' * 80}\n")
        return True
