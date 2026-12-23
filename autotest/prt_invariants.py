"""
Checks that hold for the track output of every PRT model. The test
framework runs them after each successful simulation.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from prt_test_utils import get_track_dtype

PARTICLE = ["imdl", "iprp", "irpt", "trelease"]
RELEASE, TERMINATE, USERTIME = 0, 3, 5  # ireason
ACTIVE, UNRELEASED = 1, 8  # istatus
TOL = 1e-6  # distance a point may be outside its cell, relative to cell size


def check_prt_invariants(sim):
    """
    Check the track output of each PRT model in a simulation.

    - All of a model's track files have the same records.
    - Each particle is released once, first, at its release time, and
      terminates once, last, with a termination status.
    - Time never goes backwards.
    - A user-specified tracking time is reported once per particle.
    - Each point is in the cell it is reported in, and so is the point
      before it, so tracks are continuous.
    """
    for name in sim.model_names:
        model = sim.get_model(name)
        if model.model_type.startswith("prt"):
            tracks = load_tracks(model, Path(sim.sim_path))
            if tracks is not None and len(tracks):
                check_events(tracks, model)
                check_positions(tracks, model)


def fail_if(bad, tracks, msg):
    """Fail if any rows are bad, showing the first few."""
    if bad.any():
        cols = [*PARTICLE, "kper", "kstp", "icell", "istatus", "ireason"]
        rows = tracks.loc[bad, [*cols, "t", "x", "y", "z"]]
        raise AssertionError(f"{msg} ({len(rows)} records):\n{rows.head()}")


def is_selected(model, event):
    """Whether an event is reported. All are, if none are selected."""
    oc = model.get_package("oc")
    events = ["release", "exit", "subfeature_exit", "timestep"]
    events += ["terminate", "weaksink", "usertime", "dropped"]
    selected = [e for e in events if oc and getattr(oc, f"track_{e}").get_data()]
    return not selected or event in selected


def load_tracks(model, ws):
    """
    Load a model's track records, checking that all of its track files
    agree. Returns None if there are no track files.
    """
    prps = [p for p in model.packagelist if p.package_type == "prp"]
    files = []
    for iprp, package in enumerate([model.get_package("oc"), *prps]):
        for read, option in (
            (read_binary, "track_filerecord"),
            (read_csv, "trackcsv_filerecord"),
        ):
            record = getattr(package, option).get_data() if package else None
            if record is not None:
                files.append((iprp, read(ws / record[0][0])))
    if not files:
        return None

    # without a file for the whole model, combine the packages' files
    if files[0][0] == 0:
        tracks = files[0][1]
    else:
        tracks = pd.concat(dict(files).values(), ignore_index=True)

    for iprp, actual in files:
        expected = tracks[tracks.iprp == iprp] if iprp else tracks
        pd.testing.assert_frame_equal(
            actual.reset_index(drop=True),
            expected.reset_index(drop=True),
            check_dtype=False,
            rtol=1e-12,
            atol=0,
            obj="Track file",
        )
    return tracks


def read_binary(path):
    dtype = get_track_dtype(path.with_name(f"{path.name}.hdr"))
    tracks = pd.DataFrame(np.fromfile(path, dtype=dtype))
    tracks["name"] = tracks["name"].str.decode("ascii").str.strip()
    return tracks


def read_csv(path):
    tracks = pd.read_csv(path, dtype={"name": str}, keep_default_na=False)
    tracks["name"] = tracks["name"].str.strip()
    return tracks


def check_events(tracks, model):
    particles = tracks.groupby(PARTICLE, sort=False)
    first = particles.cumcount() == 0
    last = particles.cumcount(ascending=False) == 0
    release = tracks.ireason == RELEASE
    terminate = tracks.ireason == TERMINATE
    unreleased = tracks.istatus == UNRELEASED

    fail_if(release & ~first, tracks, "Release is not a particle's first event")
    fail_if(terminate & ~last, tracks, "Termination is not a particle's last event")
    if is_selected(model, "release"):
        fail_if(first & ~release & ~unreleased, tracks, "Particle not released")
    if is_selected(model, "terminate"):
        fail_if(last & ~terminate, tracks, "Particle not terminated")
    fail_if(
        terminate == (tracks.istatus <= ACTIVE),
        tracks,
        "Status does not agree with event",
    )

    fail_if(
        release & (tracks.t != tracks.trelease),
        tracks,
        "Release is not at the release time",
    )
    backwards = (particles[["kper", "t"]].diff() < 0).any(axis=1)
    backwards |= tracks.groupby([*PARTICLE, "kper"]).kstp.diff() < 0
    fail_if(backwards, tracks, "Time goes backwards")
    fail_if(
        (tracks.ireason == USERTIME)
        & tracks.duplicated([*PARTICLE, "ireason", "t"], keep="first"),
        tracks,
        "User-specified tracking time is reported again",
    )


def check_positions(tracks, model):
    outlines, top, bottom = get_cells(model)
    icell = tracks.icell.to_numpy() - 1
    outlines = outlines[icell % len(outlines)]
    released = tracks.ireason == RELEASE

    # a release point can be outside its cell, if release points aren't
    # checked. the particle moves into the cell when tracking starts
    outside = distance_outside(outlines, tracks.x, tracks.y) > TOL
    fail_if(outside & ~released, tracks, "Point is outside its cell")
    ztol = TOL * (top - bottom)[icell]
    outside = (tracks.z > top[icell] + ztol) | (tracks.z < bottom[icell] - ztol)
    fail_if(outside & ~released, tracks, "Point is above or below its cell")

    # if cell exits are reported, a particle can't cross more than one
    # cell between records
    if is_selected(model, "exit"):
        previous = tracks.groupby(PARTICLE)[["x", "y", "ireason"]].shift()
        outside = distance_outside(outlines, previous.x, previous.y) > TOL
        fail_if(
            outside & (previous.ireason != RELEASE),
            tracks,
            "Particle entered its cell from a point outside it",
        )


def get_cells(model):
    """
    Get the outline of each cell in a layer, and the top and bottom of
    each cell in the grid, in model coordinates.
    """
    dis = model.get_package("disv")
    if dis is None:
        dis = model.get_package("dis")
        x = np.append(0, np.cumsum(dis.delr.array))
        y = np.append(0, np.cumsum(dis.delc.array[::-1]))[::-1]
        x0, y0 = np.meshgrid(x[:-1], y[:-1])
        x1, y1 = np.meshgrid(x[1:], y[1:])
        corners = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]
        outlines = np.array([[x.ravel(), y.ravel()] for x, y in corners])
        outlines = outlines.transpose(2, 0, 1)
    else:
        verts = {v[0]: (v[1], v[2]) for v in dis.vertices.array}
        cells = [[verts[i] for i in list(c)[4 : 4 + c[3]]] for c in dis.cell2d.array]
        # repeat the last vertex so all outlines have the same length
        size = max(len(c) for c in cells)
        outlines = np.array([c + c[-1:] * (size - len(c)) for c in cells])
    bottom = dis.botm.array.ravel()
    top = np.append(dis.top.array, bottom)[: len(bottom)]
    return outlines, top, bottom


def distance_outside(outlines, x, y):
    """
    Distance from each point to the convex cell outline paired with it,
    relative to cell size. Negative if the point is inside.
    """
    (x0, y0), (x1, y1) = outlines.T, np.roll(outlines, -1, axis=1).T
    dx, dy = x1 - x0, y1 - y0
    length = np.hypot(dx, dy)
    # vertices relative to the first, to avoid roundoff
    xr, yr = x0 - x0[0], y0 - y0[0]
    area = 0.5 * np.sum(xr * dy - yr * dx, axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        cross = dy * (x.to_numpy() - x0) - dx * (y.to_numpy() - y0)
        distance = np.where(length > 0, np.sign(area) * cross / length, -np.inf)
    return distance.max(axis=0) / np.sqrt(np.abs(area))
