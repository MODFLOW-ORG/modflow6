import faulthandler
import os
import sys
import threading
import traceback
from pathlib import Path
from warnings import warn

import framework
import pytest
from modflow_devtools.ostags import get_binary_suffixes

pytest_plugins = ["modflow_devtools.fixtures", "modflow_devtools.snapshots"]
project_root_path = Path(__file__).resolve().parent.parent


_exe_ext, _lib_ext = get_binary_suffixes(sys.platform)
_binaries_path = project_root_path / "bin"


def _get_binaries(bin_path: Path) -> dict[str, list[tuple[str, Path]]]:
    dl_bin_path = bin_path / "downloaded"
    rb_bin_path = bin_path / "rebuilt"
    return {
        "development": [
            ("mf6", bin_path / f"mf6{_exe_ext}"),
            ("libmf6", bin_path / f"libmf6{_lib_ext}"),
            ("mf5to6", bin_path / f"mf5to6{_exe_ext}"),
            ("zbud6", bin_path / f"zbud6{_exe_ext}"),
        ],
        "downloaded": [
            ("mf2000", dl_bin_path / f"mf2000{_exe_ext}"),
            ("mf2005", dl_bin_path / f"mf2005dbl{_exe_ext}"),
            ("mfnwt", dl_bin_path / f"mfnwtdbl{_exe_ext}"),
            ("mfusg", dl_bin_path / f"mfusgdbl{_exe_ext}"),
            ("mflgr", dl_bin_path / f"mflgrdbl{_exe_ext}"),
            ("mf2005s", dl_bin_path / f"mf2005{_exe_ext}"),
            ("mt3dms", dl_bin_path / f"mt3dms{_exe_ext}"),
            ("crt", dl_bin_path / f"crt{_exe_ext}"),
            ("gridgen", dl_bin_path / f"gridgen{_exe_ext}"),
            ("mp6", dl_bin_path / f"mp6{_exe_ext}"),
            ("mp7", dl_bin_path / f"mp7{_exe_ext}"),
            ("swtv4", dl_bin_path / f"swtv4{_exe_ext}"),
            ("sutra", dl_bin_path / f"sutra{_exe_ext}"),
            ("triangle", dl_bin_path / f"triangle{_exe_ext}"),
            ("vs2dt", dl_bin_path / f"vs2dt{_exe_ext}"),
            ("zonbudusg", dl_bin_path / f"zonbudusg{_exe_ext}"),
        ],
        "rebuilt": [
            ("mf6_regression", rb_bin_path / f"mf6{_exe_ext}"),
            ("libmf6_regression", rb_bin_path / f"libmf6{_lib_ext}"),
            ("mf5to6_regression", rb_bin_path / f"mf5to6{_exe_ext}"),
            ("zbud6_regression", rb_bin_path / f"zbud6{_exe_ext}"),
        ],
    }


_binaries = _get_binaries(_binaries_path)


@pytest.fixture(scope="session")
def bin_path(request) -> Path:
    """
    The directory containing binaries. Binaries under test live at the top
    level of this directory. Binaries downloaded from GitHub and/or built
    from the last official release are in subdirectories of this directory
    named "downloaded" and "rebuilt", respectively. Defaults to the project
    bin directory, override with the --bin-path command line option.
    """
    path = request.config.getoption("--bin-path")
    return Path(path).expanduser().resolve() if path else _binaries_path


@pytest.fixture(scope="session")
def targets(bin_path) -> dict[str, Path]:
    """
    Target executables for tests. These include local development builds as
    well as binaries 1) downloaded from GitHub and 2) rebuilt from the last
    official release.
    """

    d = dict()
    binaries = _get_binaries(bin_path)
    for k, v in binaries["development"]:
        # require development binaries
        assert v.is_file(), f"Couldn't find binary '{k}' expected at: {v}"
        d[k] = v
    for k, v in binaries["downloaded"]:
        # downloaded binaries are optional
        if v.is_file():
            d[k] = v
        else:
            warn(f"Couldn't find downloaded binary '{k}' expected at: {v}")
    for k, v in binaries["rebuilt"]:
        # rebuilt binaries are optional
        if v.is_file():
            d[k] = v
        else:
            warn(f"Couldn't find rebuilt binary '{k}' expected at: {v}")
    return d


def try_get_target(targets: dict[str, Path], name: str) -> Path:
    """Try to retrieve the path to a binary. If the binary is a development
    target and can't be found, an error is raised. Otherwise (if the binary
    is downloaded or rebuilt) the test is skipped. This is to allow testing
    without downloaded or rebuilt binaries, e.g. if the network is down."""

    exe = targets.get(name)
    if exe:
        return exe
    elif name in _binaries["development"]:
        raise ValueError(f"Couldn't find binary '{name}'")
    else:
        pytest.skip(f"Couldn't find binary '{name}'")


@pytest.fixture
def original_regression(request) -> bool:
    """
    Whether to use the legacy regression test mechanism. This will run MF6
    models alongside non-MF6 model codes (e.g. MF2005) and compare results.

    The default regression test mechanism compares the MF6 under test with
    the latest MF6 release rebuilt in develop mode.
    """
    return request.config.getoption("--original-regression")


@pytest.fixture
def plot(request) -> bool:
    """
    Whether to make plots of model output. Useful for debugging.
    Disabled by default, enable with --plot on the command line.
    """
    return request.config.getoption("--plot")


@pytest.fixture(scope="session")
def markers(pytestconfig) -> str:
    """The markers used on the command line to filter tests."""
    return pytestconfig.getoption("-m")


@pytest.fixture(scope="session")
def models_path(request) -> list[Path]:
    """
    A directories containing model subdirectories. Use
    the --models-path command line option once or more to specify
    model directories. If at least one --models_path is provided,
    external tests (i.e. those using models from an external repo)
    will run against model input files found in the given location
    on the local filesystem rather than model input files from the
    official model registry. This is useful for testing changes to
    test model input files during MF6 development.
    """
    paths = request.config.getoption("--models-path") or []
    return [Path(p).expanduser().resolve().absolute() for p in paths]


def pytest_addoption(parser):
    parser.addoption(
        "--original-regression",
        action="store_true",
        default=False,
        help="use non-MF6 models for regression tests",
    )
    parser.addoption(
        "--parallel",
        action="store_true",
        default=False,
        help="include parallel test cases",
    )
    parser.addoption(
        "--netcdf",
        action="store_true",
        default=False,
        help="include netcdf test cases",
    )
    parser.addoption(
        "--flopy4",
        action="store_true",
        default=False,
        help="run the comparisons with a flopy4 re-write of the simulation "
        "(flopy4 marker); requires flopy4",
    )
    parser.addoption(
        "--plot",
        action="store_true",
        default=False,
        help="make plots of model output",
    )
    parser.addoption(
        "--bin-path",
        action="store",
        type=str,
        help="directory containing binaries to test, with subdirectories "
        "'downloaded' and 'rebuilt' for other programs and the last release "
        "rebuilt in develop mode. default is the project bin directory.",
    )
    parser.addoption(
        "--models-path",
        action="append",
        type=str,
        help="directory containing model subdirectories. set this to run external "
        "tests (i.e. those using models from an external repo) against local model "
        "input files rather than input files from the official model registry.",
    )
    parser.addoption(
        "--namefile-pattern",
        action="store",
        type=str,
        default="mfsim.nam",
        help="namefile pattern to use when indexing models when --models-path is set."
        "does nothing otherwise. default is 'mfsim.nam'.",
    )
    parser.addoption(
        "--run-timeout",
        action="store",
        type=float,
        default=1800,
        help="seconds after which a test framework model run is terminated and "
        "fails. 0 disables. default is 1800.",
    )
    parser.addoption(
        "--test-timeout",
        action="store",
        type=float,
        default=3600,
        help="seconds after which a test aborts its process, reporting the test "
        "and thread stacks. 0 disables. the timeout marker overrides it.",
    )


_stderr = None


def pytest_configure(config):
    global _stderr
    framework.RUN_TIMEOUT = config.getoption("--run-timeout")
    # pytest captures fd 2 to a temp file and reads it after the test.
    # os._exit skips that, so write timeout reports to a copy of fd 2.
    _stderr = os.fdopen(os.dup(2), "w")


@pytest.hookimpl(wrapper=True)
def pytest_runtest_protocol(item, nextitem):
    marker = item.get_closest_marker("timeout")
    timeout = marker.args[0] if marker else item.config.getoption("--test-timeout")
    if not timeout:
        return (yield)

    ident = threading.get_ident()

    def expire():
        # report the test thread's stack from the test file down
        stack = traceback.extract_stack(sys._current_frames()[ident])
        path = str(item.path)
        start = next((i for i, f in enumerate(stack) if f.filename == path), 0)
        _stderr.write(
            f"\n{item.nodeid} timed out after {timeout:g} s\n"
            + "".join(traceback.format_list(stack[start:]))
        )
        # python can't stop another thread, so end the process.
        # os._exit skips cleanup and buffer flushing, hence the flush.
        _stderr.flush()
        os._exit(1)

    # the timer thread runs while the test waits on a subprocess or
    # a ctypes call. faulthandler's watchdog runs even if it doesn't.
    timer = threading.Timer(timeout, expire)
    timer.daemon = True
    timer.start()
    faulthandler.dump_traceback_later(timeout + 60, exit=True, file=_stderr)
    try:
        return (yield)
    finally:
        timer.cancel()
        faulthandler.cancel_dump_traceback_later()


def pytest_configure(config):
    if config.getoption("--flopy4"):
        try:
            import flopy4  # noqa: F401
        except ImportError as e:
            raise pytest.UsageError(f"--flopy4 needs flopy4 installed: {e}")


def pytest_collection_modifyitems(config, items):
    # derive "flopy4" and "netcdf" from each case's `compare` parameter rather
    # than a hand-written mark, so the two can't drift apart. a case that uses
    # flopy4 without a `compare` parameter needs an explicit
    # `@pytest.mark.flopy4`.
    from rerun import FLOPY4_COMPARISONS, NETCDF_COMPARISONS

    for item in items:
        callspec = getattr(item, "callspec", None)
        compare_val = callspec.params.get("compare") if callspec else None
        if compare_val in FLOPY4_COMPARISONS:
            item.add_marker(pytest.mark.flopy4)
        if compare_val in NETCDF_COMPARISONS:
            item.add_marker(pytest.mark.netcdf)

    if not config.getoption("--parallel"):
        skip_parallel = pytest.mark.skip(reason="need --parallel option to run")
        for item in items:
            if "parallel" in item.keywords:
                item.add_marker(skip_parallel)

    if not config.getoption("--netcdf"):
        skip_netcdf = pytest.mark.skip(reason="need --netcdf option to run")
        for item in items:
            if "netcdf" in item.keywords:
                item.add_marker(skip_netcdf)

    if not config.getoption("--flopy4"):
        skip_fp4 = pytest.mark.skip(reason="need --flopy4 option to run")
        for item in items:
            if "flopy4" in item.keywords:
                item.add_marker(skip_fp4)
