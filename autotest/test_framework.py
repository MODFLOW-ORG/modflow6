import sys
import time

from framework import run_command


def python(code):
    return [sys.executable, "-c", code]


def test_run_command_success(function_tmpdir):
    success, buff = run_command(python("print('Normal termination')"), function_tmpdir)
    assert success
    assert buff == ["Normal termination"]


def test_run_command_success_per_process(function_tmpdir):
    success, _ = run_command(
        python("print('Normal termination')"), function_tmpdir, nprocs=2
    )
    assert not success


def test_run_command_timeout(function_tmpdir):
    start = time.monotonic()
    success, buff = run_command(
        python("import time; time.sleep(60)"), function_tmpdir, timeout=1
    )
    assert not success
    assert time.monotonic() - start < 30
    assert "timed out after 1 s" in buff[-1]
