import filecmp
import os
import shutil
from collections.abc import Callable, Iterable
from itertools import repeat
from pathlib import Path
from subprocess import PIPE, STDOUT, Popen
from threading import Event, Timer
from traceback import format_exc
from warnings import warn

import flopy
from compare import (
    Comparison,
    adjust_htol,
    dependent_variable_text,
    detect_comparison,
    get_comparison_files,
    get_mf6_files,
    get_namefiles,
    get_rclose,
)
from flopy.mbase import BaseModel
from flopy.mf6 import MFSimulation
from flopy.utils.compare import compare_cell_budget, compare_heads
from modflow_devtools.misc import get_ostag, is_in_ci
from rerun import RERUNS, copy_for_rerun

DNODATA = 3.0e30
RUN_TIMEOUT: float | None = None  # seconds, set from --run-timeout in conftest.py
EXTTEXT = {
    "hds": "head",
    "hed": "head",
    "bhd": "head",
    "ucn": "concentration",
    "cbc": "cell-by-cell",
}
HDS_EXT = (
    "hds",
    "hed",
    "bhd",
    "ahd",
    "bin",
)
CBC_EXT = (
    "cbc",
    "bud",
)


def api_return(success, model_ws) -> tuple[bool, list[str]]:
    """
    parse libmf6 stdout shared object file
    """
    fpth = os.path.join(model_ws, "mfsim.stdout")
    return success, open(fpth).readlines()


def get_mfsim_lst_tail(path: os.PathLike, lines=100) -> str:
    """Get the tail of the mfsim.lst listing file"""
    msg = ""
    _lines = open(path).read().splitlines()
    msg = "\n" + 79 * "-" + "\n"
    i0 = -lines if len(_lines) > lines else 0
    for line in _lines[i0:]:
        if len(line) > 0:
            msg += f"{line}\n"
    msg += 79 * "-" + "\n\n"
    return msg


def get_workspace(sim_or_model) -> Path:
    if isinstance(sim_or_model, MFSimulation):
        return sim_or_model.sim_path
    elif isinstance(sim_or_model, BaseModel):
        return Path(sim_or_model.model_ws)
    else:
        raise ValueError(f"Unsupported model type: {type(sim_or_model)}")


def run_command(
    cmd: list, workspace, nprocs: int = 1, timeout: float | None = None
) -> tuple[bool, list[str]]:
    """
    Run a command in the workspace, printing and collecting its output.
    The run succeeds if every process reports normal termination. If
    `timeout` is set, the process is terminated after that many seconds
    and the run fails.
    """
    proc = Popen([str(c) for c in cmd], stdout=PIPE, stderr=STDOUT, cwd=workspace)
    timed_out = Event()

    def expire():
        timed_out.set()
        proc.terminate()

    timer = Timer(timeout, expire) if timeout else None
    if timer:
        timer.start()

    nr_success = 0
    buff = []
    try:
        for raw in iter(proc.stdout.readline, b""):
            line = raw.decode("utf-8").rstrip("\r\n")
            if "normal termination" in line.lower():
                nr_success += 1
            print(line)
            buff.append(line)
        proc.wait()
    finally:
        if timer:
            timer.cancel()

    if timed_out.is_set():
        msg = f"Run timed out after {timeout:g} s"
        print(msg)
        buff.append(msg)
        return False, buff
    return nr_success >= nprocs, buff


def mpiexec_command(workspace, target, ncpus) -> list:
    if get_ostag() in ["win64"]:
        return ["mpiexec", "-np", ncpus, target, "-p"]
    if not is_in_ci() and get_ostag() in ["mac"]:
        oversubscribed = ["--hostfile", "localhost"]
        with open(f"{workspace}/localhost", "w") as f:
            f.write(f"localhost slots={ncpus}\n")
    else:
        oversubscribed = ["--oversubscribe"]
    return ["mpiexec", *oversubscribed, "-np", ncpus, target, "-p"]


def write_input(*sims, overwrite: bool = True, verbose: bool = True):
    """
    Write input files for `flopy.mf6.MFSimulation` or `flopy.mbase.BaseModel`.

    Parameters
    ----------

    sims : arbitrary list
        Simulations or models
    verbose : bool, optional
        whether to show verbose output
    """

    if sims is None:
        warn("No simulations or models!")
        return

    # write input files for each model or simulation
    for sim in sims:
        if sim is None:
            continue

        if isinstance(sim, flopy.mf6.MFSimulation):
            workspace = Path(sim.sim_path)
            if any(workspace.glob("*")) and not overwrite:
                warn("Workspace is not empty, not writing input files")
                return
            if verbose:
                print(f"Writing mf6 simulation '{sim.name}' to: {sim.sim_path}")
            sim.write_simulation()
        elif isinstance(sim, flopy.mbase.BaseModel):
            workspace = Path(sim.model_ws)
            if any(workspace.glob("*")) and not overwrite:
                warn("Workspace is not empty, not writing input files")
                return
            if verbose:
                print(f"Writing {type(sim)} model '{sim.name}' to: {sim.model_ws}")
            sim.write_input()
        else:
            raise ValueError(f"Unsupported simulation/model type: {type(sim)}")


class TestFramework:
    """
    Defines a MODFLOW 6 end-to-end integration test. Configurable
    hooks are available to build models and evaluate/plot results.
    Regression testing is also supported, allowing for comparisons
    with previous versions of MODFLOW 6 or other MODFLOW programs.

    There are three main hooks:

        - `build`: function to build the simulation(s) or model(s)
        - `check`: function to evaluate the results of the model(s)
        - `plot`: function to create plots of the results

    There are several supported comparison scenarios: typically,
    the test framework compares the output of the MF6 under test
    to the latest MF6 release. The "original" regression testing
    approach is also still supported, in which MF6 is compared to
    another program, e.g. MODFLOW-2005, MODFLOW-NWT, MODFLOW-USG.

    Parameters
    ----------
    name : str
        The test name
    workspace : pathlike
        The test workspace
    targets : dict
        Binary targets to test against. Development binaries are
        required, downloads/rebuilt binaries are optional (if not
        found, comparisons and regression tests will be skipped).
        Dictionary maps target names to paths. The test framework
        will refuse to run a program if it is not a known target.
    api_func: callable, optional
        User defined function to invoke the MODFLOW API, accepting
        the MF6 library path and the test workspace as parameters.
    build : callable, optional
        User defined function returning one or more simulations/models.
        Takes `self` as input. This is the place to build simulations.
        If no build function is provided, input files must be written
        to the test `workspace` prior to calling `run()`.
    check : callable, optional
        User defined function to evaluate results of the simulation.
        Takes `self` as input. This is a good place for assertions.
    check_rerun : callable, optional
        Function to re-check results after a re-run comparison (flopy4
        re-write or MF6 export), with `self.workspace` retargeted to the
        comparison directory. Defaults to `check`. Only `self.workspace` is
        retargeted: a check reading output through the flopy simulations
        reads the original run's.
    plot: callable, optional
        User defined function to create plots of the results.
    compare: str or Comparison, optional
        Selects the comparison type or program name. If a string,
        must be a key into the `targets` dictionary, i.e. a valid
        program to use for comparison. Acceptable values: auto,
        mf6, mf6_regression, libmf6, mf2005, mfnwt, mflgr, mfnwt.
        If 'auto', the program to use is determined automatically
        by the contents of the comparison model/simulation folder.
    parallel : bool, optional
        Whether to test mf6 parallel capabilities.
    ncpus : int, optional
        Number of CPUs for mf6 parallel testing.
    htol : float, optional
        Tolerance for result comparisons.
    rclose : float, optional
        Residual tolerance for convergence
    overwrite : bool, optional
        Whether to overwrite existing output files in the workspace.
    verbose: bool, optional
        Whether to show verbose output
    xfail : bool, optional
        Whether the test is expected to fail
    timeout : float, optional
        Seconds after which each model run is terminated and fails.
        Defaults to `RUN_TIMEOUT`. Zero disables the timeout. Does
        not apply to `api_func`.

    """

    # tell pytest this class doesn't contain tests, don't collect it
    __test__ = False

    def __init__(
        self,
        name: str,
        workspace: str | os.PathLike,
        targets: dict[str, Path],
        api_func: Callable | None = None,
        build: Callable | None = None,
        check: Callable | None = None,
        check_rerun: Callable | None = None,
        plot: Callable | None = None,
        compare: str | Comparison | None = "auto",
        parallel: bool = False,
        ncpus: int = 1,
        htol: float | None = None,
        rclose: float | None = None,
        overwrite: bool = True,
        verbose: bool = False,
        xfail: bool | list[bool] = False,
        cargs: list | None = None,
        timeout: float | None = None,
    ):
        # make sure workspace exists
        workspace = Path(workspace).expanduser().absolute()
        assert workspace.is_dir(), f"{workspace} is not a valid directory"
        if verbose:
            print("Initializing test", name, "in workspace", workspace)

        self.name = name
        self.workspace = workspace
        self.targets = targets
        self.build = build
        self.check = check
        self.check_rerun = check_rerun
        self.plot = plot
        self.parallel = parallel
        self.ncpus = [ncpus] if isinstance(ncpus, int) else ncpus
        self.api_func = api_func
        self.compare = Comparison(compare) if compare else None
        assert check_rerun is None or self.compare in RERUNS, (
            "check_rerun needs a re-run comparison"
        )
        self.outp = None
        self.htol = 0.001 if htol is None else htol
        self.rclose = 0.001 if rclose is None else rclose
        self.overwrite = overwrite
        self.verbose = verbose
        self.xfail = [xfail] if isinstance(xfail, bool) else xfail
        self.cargs = cargs
        self.timeout = RUN_TIMEOUT if timeout is None else timeout

    def __repr__(self):
        return self.name

    # private

    def _compare_file(
        self, fpth0, fpth1, outfile, htol, text, i, label=None, rerun=False
    ) -> bool:
        """Compare a dependent-variable output file with compare_heads. For a
        re-run, a file flopy's head file reader can't read (e.g. an SFT or
        IST output file) must instead be the same, byte for byte."""
        label = label or text
        try:
            success = compare_heads(
                None,
                None,
                precision="double",
                htol=htol,
                text=text,
                outfile=outfile,
                files1=fpth0,
                files2=fpth1,
                verbose=self.verbose,
            )
        except EOFError:
            if not rerun:
                raise
            success = filecmp.cmp(fpth0, fpth1, shallow=False)
        print(
            f"{label} comparison {i + 1}" + f"{self.name} ({os.path.basename(fpth0)})"
        )
        return success

    def _compare_heads(
        self,
        cpth=None,
        extensions="hds",
        mf6=False,
        htol=0.001,
        cmp_dir="mf6_regression",
        workspace=None,
        rerun=False,
    ) -> bool:
        if isinstance(extensions, str):
            extensions = [extensions]

        if cpth:
            files1 = []
            files2 = []
            exfiles = []
            for file1 in self.outp:
                ext = os.path.splitext(file1)[1][1:]
                if ext.lower() in extensions:
                    # simulation file
                    pth = os.path.join(self.workspace, file1)
                    files1.append(pth)

                    # look for an exclusion file
                    pth = os.path.join(self.workspace, file1 + ".ex")
                    exfiles.append(pth if os.path.isfile(pth) else None)

                    # look for a comparison file
                    coutp = None
                    if mf6:
                        _, coutp = get_mf6_files(cpth / "mfsim.nam")
                    if coutp is not None:
                        for file2 in coutp:
                            ext = os.path.splitext(file2)[1][1:]
                            if ext.lower() in extensions:
                                files2.append(os.path.join(cpth, file2))
                    else:
                        files2.append(None)

            # todo: clean up namfile path detection?
            nf = next(iter(get_namefiles(cpth)), None)
            cmp_namefile = (
                None
                if self.compare
                in [Comparison.MF6, Comparison.MF6_REGRESSION, Comparison.LIBMF6]
                else os.path.basename(nf)
                if nf
                else None
            )
            if cmp_namefile is None:
                pth = None
            else:
                pth = os.path.join(cpth, cmp_namefile)

            for i in range(len(files1)):
                file1 = files1[i]
                ext = os.path.splitext(file1)[1][1:].lower()
                outfile = os.path.splitext(os.path.basename(file1))[0]
                outfile = os.path.join(self.workspace, outfile + "." + ext + ".cmp.out")
                file2 = None if files2 is None else files2[i]

                # set exfile
                exfile = None
                if file2 is None:
                    if len(exfiles) > 0:
                        exfile = exfiles[i]
                        if exfile is not None:
                            print(f"Exclusion file {i + 1}", os.path.basename(exfile))

                # make comparison
                success = compare_heads(
                    None,
                    pth,
                    precision="double",
                    text=EXTTEXT[ext],
                    outfile=outfile,
                    files1=file1,
                    files2=file2,
                    htol=htol,
                    difftol=True,
                    verbose=self.verbose,
                    exfile=exfile,
                )
                print(f"{EXTTEXT[ext]} comparison {i + 1}", self.name)
                if not success:
                    return False
            return True

        # otherwise it's a regression comparison
        ws = workspace or self.workspace
        files0, files1 = get_comparison_files(ws, extensions, cmp_dir)
        extension = "hds"
        for i, (fpth0, fpth1) in enumerate(zip(files0, files1)):
            outfile = os.path.splitext(os.path.basename(fpth0))[0]
            outfile = os.path.join(ws, outfile + f".{extension}.cmp.out")
            if not self._compare_file(
                fpth0, fpth1, outfile, htol, EXTTEXT[extension], i, rerun=rerun
            ):
                return False
        return True

    def _compare_concentrations(
        self,
        extensions="ucn",
        htol=0.001,
        cmp_dir="mf6_regression",
        workspace=None,
        rerun=False,
    ) -> bool:
        if isinstance(extensions, str):
            extensions = [extensions]

        ws = workspace or self.workspace
        files0, files1 = get_comparison_files(ws, extensions, cmp_dir)
        extension = "ucn"
        for i, (fpth0, fpth1) in enumerate(zip(files0, files1)):
            outfile = os.path.splitext(os.path.basename(fpth0))[0]
            outfile = os.path.join(ws, outfile + f".{extension}.cmp.out")
            # a re-run's file may hold another dependent variable, e.g. GWE
            # temperature
            text = EXTTEXT[extension]
            if rerun:
                text = dependent_variable_text(fpth0, text)
            if not self._compare_file(
                fpth0,
                fpth1,
                outfile,
                htol,
                text,
                i,
                label=EXTTEXT[extension],
                rerun=rerun,
            ):
                return False
        return True

    def _compare_budgets(
        self,
        extensions="cbc",
        rclose=0.001,
        cmp_dir="mf6_regression",
        workspace=None,
        rerun=False,
    ) -> bool:
        if isinstance(extensions, str):
            extensions = [extensions]
        ws = workspace or self.workspace
        files0, files1 = get_comparison_files(ws, extensions, cmp_dir)
        extension = "cbc"
        for i, (fpth0, fpth1) in enumerate(zip(files0, files1)):
            print(
                f"{EXTTEXT[extension]} comparison {i + 1}",
                f"{self.name} ({os.path.basename(fpth0)})",
            )
            # a budget file with nothing saved is written empty
            if rerun and os.path.getsize(fpth0) == 0 and os.path.getsize(fpth1) == 0:
                continue
            outname = os.path.splitext(os.path.basename(fpth0))[0]
            outfile = os.path.join(ws, f"{outname}.{extension}.cmp.out")
            success = compare_cell_budget(fpth0, fpth1, outfile=outfile, rclose=rclose)
            if not success:
                return False
        return True

    def _rerun_sims(self) -> list[tuple[Path, MFSimulation | None, int, bool]]:
        """(workspace relative to the test's, flopy simulation, ncpus, xfail)
        of each MF6 simulation a re-run comparison re-runs, in run order."""
        sims = [
            (s, n, x)
            for s, n, x in zip(self.sims, self.ncpus, self.xfail)
            if isinstance(s, MFSimulation)
        ]
        if not sims:
            return [(Path("."), None, self.ncpus[0], self.xfail[0])]
        return [
            (Path(get_workspace(s)).absolute().relative_to(self.workspace), s, n, x)
            for s, n, x in sims
        ]

    def _run_rerun(self):
        """Copy the test's simulations into the comparison's workspace,
        re-write each with the comparison's `RERUNS` steps, and run it."""
        rerun = RERUNS[self.compare]
        name = self.compare.value
        sims = self._rerun_sims()
        if rerun.validate:
            assert all(sim for _, sim, _, _ in sims), (
                f"{name} needs a flopy simulation per workspace"
            )
            assert not self.cargs and all(n == 1 and not x for *_, n, x in sims), (
                f"{name} supports serial, passing tests without command line arguments"
            )
        workspace = self.workspace / name
        copy_for_rerun(self.workspace, workspace, [d for d, *_ in sims])
        for sim_dir, sim, _, _ in sims:
            rerun.prepare(workspace / sim_dir, sim)
        for sim_dir, sim, ncpus, xfail in sims:
            sim_ws = workspace / sim_dir
            if rerun.validate:
                success, _, error = self._run(
                    sim_ws, self.targets["mf6"], cargs=["--mode=validate"]
                )
                assert success, f"{name} validate run failed: {sim_ws}" + (
                    f"\n{error}" if error else ""
                )
                rerun.validate(sim_ws, sim)
            success, _, error = self._run(
                sim_ws, self.targets["mf6"], xfail=xfail, ncpus=ncpus
            )
            assert success, (
                f"{name} simulation "
                f"{'should have failed' if xfail else 'failed'}: {sim_ws}"
                + (f"\n{error}" if error else "")
            )
            if rerun.check and not xfail:
                rerun.check(sim_ws)

    def _compare_rerun(self, comparison: Comparison):
        """Compare each simulation's output with its re-run's."""
        for sim_dir, _, _, xfail in self._rerun_sims():
            if xfail:
                # an expected failure has no output; its re-run is only
                # checked to fail too
                continue
            ws = self.workspace / sim_dir
            cmp_dir = os.path.relpath(self.workspace / comparison.value / sim_dir, ws)
            if not RERUNS[comparison].flopy4:
                # input read from MF6's export must affect some compared output
                files, _ = get_comparison_files(
                    ws, [*HDS_EXT, *CBC_EXT, "ucn"], cmp_dir
                )
                assert files, f"no output to compare: {sim_dir}"
            htol = adjust_htol(ws, self.htol)
            rclose = get_rclose(ws)
            assert self._compare_heads(
                extensions=HDS_EXT, htol=htol, cmp_dir=cmp_dir, workspace=ws, rerun=True
            ), f"head comparison failed: {sim_dir}"
            assert self._compare_budgets(
                extensions=CBC_EXT,
                rclose=rclose,
                cmp_dir=cmp_dir,
                workspace=ws,
                rerun=True,
            ), f"budget comparison failed: {sim_dir}"
            assert self._compare_concentrations(
                htol=htol, cmp_dir=cmp_dir, workspace=ws, rerun=True
            ), f"concentration comparison failed: {sim_dir}"

    def _compare(self, comparison: Comparison):
        """
        Compare the main simulation's output with that of another simulation or model.

        compare : str
            The comparison executable name: mf6, mf6_regression, libmf6, mf2005,
            mfnwt, mflgr, or mfusg.
        """

        if self.verbose:
            print("Comparison test", self.name)

        # adjust htol if < IMS outer_dvclose, and rclose for budget comparisons
        htol = adjust_htol(self.workspace, self.htol)
        rclose = get_rclose(self.workspace)
        cmp_path = self.workspace / comparison.value
        if comparison == Comparison.MF6_REGRESSION:
            assert self._compare_heads(extensions=HDS_EXT, htol=htol), (
                "head comparison failed"
            )
            assert self._compare_budgets(extensions=CBC_EXT, rclose=rclose), (
                "budget comparison failed"
            )
            assert self._compare_concentrations(htol=htol), (
                "concentration comparison failed"
            )
        elif comparison in RERUNS:
            self._compare_rerun(comparison)
        else:
            assert self._compare_heads(
                cpth=cmp_path,
                extensions=HDS_EXT,
                mf6=comparison in [Comparison.MF6, Comparison.LIBMF6],
                htol=htol,
            ), "head comparison failed"

    def _run(
        self,
        workspace: str | os.PathLike,
        target: str | os.PathLike,
        xfail: bool = False,
        cargs: str | None = None,
        ncpus: int = 1,
    ) -> tuple[bool, list[str], str | None]:
        """
        Run a simulation or model with FloPy.

        Returns whether the run succeeded (or, if `xfail`, failed), the
        model output, and the traceback if running raised an exception.

        workspace : str or path-like
            The simulation or model workspace
        target : str or path-like
            The target executable to use
        xfail : bool
            Whether to expect failure
        ncpus : int
            The number of CPUs for a parallel run
        """

        # make sure workspace exists
        workspace = Path(workspace).expanduser().absolute()
        assert workspace.is_dir(), f"Workspace not found: {workspace}"

        # make sure executable exists and framework knows about it.
        # shutil.which() on Windows (Python 3.12+) won't resolve a full
        # path whose extension isn't in PATHEXT (e.g. libmf6.dll), so
        # fall back to the target path itself when it doesn't resolve.
        resolved = shutil.which(str(target))
        tgt = Path(resolved) if resolved else Path(target)
        assert tgt.is_file(), f"Target executable not found: {target}"
        assert tgt in self.targets.values(), (
            "Targets must be explicitly registered with the test framework"
        )

        if self.verbose:
            print(f"Running {target} in {workspace}")

        # needed in _compare_heads()... todo: inject explicitly?
        nf = next(iter(get_namefiles(workspace)), None)
        self.cmp_namefile = (
            None
            if "mf6" in target.name or "libmf6" in target.name
            else os.path.basename(nf)
            if nf
            else None
        )

        def attempt(run, desc):
            """
            Run a callable returning (success, buff). If it raises, return
            (False, [], traceback) instead, and warn with the traceback.
            """
            try:
                success, buff = run()
                return success, buff, None
            except Exception:
                error = format_exc()
                warn(f"{desc} failed with error:\n{error}")
                return False, [], error

        # run the model
        if "libmf6" in target.name and self.api_func:
            # via MODFLOW API. assertions in api_func are test failures,
            # not model failures, so let them propagate unless the run is
            # expected to fail
            try:
                success, buff = self.api_func(target, workspace)
                error = None
            except AssertionError:
                if not xfail:
                    raise
                success, buff, error = False, [], format_exc()
            except Exception:
                error = format_exc()
                warn(f"MODFLOW API test {self.name} failed with error:\n{error}")
                success, buff = False, []
        elif "mf6" in target.name:
            if self.parallel and ncpus > 1:
                print(f"Parallel test {self.name} on {self.ncpus} processes")
                success, buff, error = attempt(
                    lambda: run_command(
                        mpiexec_command(workspace, target, ncpus),
                        workspace,
                        nprocs=ncpus,
                        timeout=self.timeout,
                    ),
                    f"MODFLOW 6 parallel test {self.name}",
                )
            else:
                if cargs is None:
                    cargs = []
                elif isinstance(cargs, str):
                    cargs = [cargs]
                success, buff, error = attempt(
                    lambda: run_command(
                        [target, "mfsim.nam", *cargs],
                        workspace,
                        timeout=self.timeout,
                    ),
                    f"MODFLOW 6 serial test {self.name}",
                )
        else:
            # non-MF6 model
            def run_other():
                nf_ext = ".mpsim" if "mp7" in target.name else ".nam"
                namefile = next(iter(workspace.glob(f"*{nf_ext}")), None)
                assert namefile, f"Control file with extension {nf_ext} not found"
                return run_command(
                    [target, namefile.name], workspace, timeout=self.timeout
                )

            success, buff, error = attempt(run_other, f"{target} model")

        if xfail:
            if success:
                warn("MODFLOW 6 model should have failed!")
                success = False
            else:
                success = True

        return success, buff, error

    # public

    def run(self):
        """
        Run the test case.
        """

        # if build fn provided, build models/simulations and write input files
        if self.build:
            sims = self.build(self)
            sims = sims if isinstance(sims, Iterable) else [sims]
            sims = [sim for sim in sims if sim]  # filter Nones
            self.sims = sims
            nsims = len(sims)
            self.buffs = list(repeat(None, nsims))

            assert len(self.xfail) in [
                1,
                nsims,
            ], "Invalid xfail: expected a single boolean or one for each model"
            if len(self.xfail) == 1 and nsims:
                self.xfail = list(repeat(self.xfail[0], nsims))

            assert len(self.ncpus) in [
                1,
                nsims,
            ], "Invalid ncpus: expected a single integer or one for each model"
            if len(self.ncpus) == 1 and nsims:
                self.ncpus = list(repeat(self.ncpus[0], nsims))

            write_input(*sims, overwrite=self.overwrite, verbose=self.verbose)
        else:
            self.sims = [MFSimulation.load(sim_ws=self.workspace)]
            self.buffs = [None]
            assert len(self.xfail) == 1, "Invalid xfail: expected a single boolean"
            assert len(self.ncpus) == 1, "Invalid ncpus: expected a single integer"

        # run models/simulations
        for i, sim_or_model in enumerate(self.sims):
            tgts = self.targets
            workspace = get_workspace(sim_or_model)
            exe_path = (
                Path(sim_or_model.exe_name) if sim_or_model.exe_name else tgts["mf6"]
            )
            target = (
                exe_path
                if exe_path in tgts.values()
                else tgts.get(exe_path.stem, tgts["mf6"])
            )
            xfail = self.xfail[i]
            cargs = self.cargs[i] if self.cargs is not None else None
            ncpus = self.ncpus[i]
            success, buff, error = self._run(workspace, target, xfail, cargs, ncpus)
            self.buffs[i] = buff  # store model output for assertions later
            assert success, (
                f"{'Simulation' if 'mf6' in str(target) else 'Model'} "
                f"{'should have failed' if xfail else 'failed'}: {workspace}"
                + (f"\n{error}" if error else "")
            )

        # setup and run comparison model(s), if enabled
        if self.compare:
            # get expected output files from main simulation -- not every
            # test has a single top-level simulation (e.g. a standalone
            # flow model plus an independent transport model consuming its
            # budget via FMI, each in its own sibling workspace), so only
            # populate this when there's a namefile to read; self.outp is
            # only consumed by _compare_heads()'s non-regression branch
            namefile = self.workspace / "mfsim.nam"
            if namefile.is_file():
                _, self.outp = get_mf6_files(namefile, self.verbose)

            # try to autodetect comparison type if enabled
            if self.compare == Comparison.AUTO:
                if self.verbose:
                    print("Auto-detecting comparison type")
                self.compare = detect_comparison(self.workspace)
            if self.compare:
                if self.verbose:
                    print(f"Using comparison type: {self.compare}")

                # copy simulation files to comparison workspace if mf6 regression
                if self.compare == Comparison.MF6_REGRESSION:
                    cmp_path = self.workspace / self.compare.value
                    if os.path.isdir(cmp_path):
                        if self.verbose:
                            print(f"Cleaning {cmp_path}")
                        shutil.rmtree(cmp_path)
                    if self.verbose:
                        print(
                            "Copying simulation files "
                            f"from {self.workspace} to {cmp_path}"
                        )
                    shutil.copytree(self.workspace, cmp_path)

                # run comparison simulation
                if self.compare in RERUNS:
                    self._run_rerun()
                elif self.compare.value not in self.targets:
                    warn(
                        f"Couldn't find comparison program '{self.compare}', "
                        "skipping comparison"
                    )
                else:
                    # todo: don't hardcode workspace or assume agreement with
                    # test case simulation workspace, set & access simulation
                    # workspaces directly
                    workspace = self.workspace / self.compare.value
                    success, _, error = self._run(
                        workspace,
                        self.targets.get(self.compare.value, self.targets["mf6"]),
                    )
                    assert success, f"Comparison model failed: {workspace}" + (
                        f"\n{error}" if error else ""
                    )

                # compare model results, if enabled
                if self.verbose and self.compare.value in self.targets:
                    print("Comparing results")
                self._compare(self.compare)

        # check results, if enabled
        if self.check or self.check_rerun:
            if self.verbose:
                print("Checking results")
            if self.check:
                self.check(self)

            # re-check a re-run comparison, against its own workspace,
            # then restore self.workspace so later steps (e.g. self.plot)
            # still see the original
            if self.compare in RERUNS:
                original_workspace = self.workspace
                self.workspace = self.workspace / self.compare.value
                try:
                    (self.check_rerun or self.check)(self)
                finally:
                    self.workspace = original_workspace

        # plot results, if enabled
        if self.plot:
            if self.verbose:
                print("Plotting results")
            self.plot(self)
