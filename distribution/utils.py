import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

_project_root_path = Path(__file__).resolve().parent.parent


def get_project_root_path():
    return _project_root_path


def get_modified_time(path: Path) -> float:
    return path.stat().st_mtime if path.is_file() else datetime.today().timestamp()


def convert_line_endings(folder, windows=True):
    """
    Convert all of the line endings to windows or unix

    """
    # Prior to zipping, enforce os line endings on all text files
    print("Converting line endings...")
    platform = sys.platform
    cmd = None
    if platform.lower() == "darwin":
        if windows:
            cmd = "find . -name '*' | xargs unix2dos"
        else:
            cmd = "find . -name '*' | xargs dos2unix"
    else:
        if windows:
            cmd = 'for /R %G in (*) do unix2dos "%G"'
        else:
            cmd = 'for /R %G in (*) do dos2unix "%G"'
    p = subprocess.Popen(cmd, cwd=folder, shell=True)
    print(p.communicate())


def split_nonnumeric(s):
    match = re.compile("[^0-9]").search(s)
    return [s[: match.start()], s[match.start() :]] if match else s
