"""
Install TeX Live (from a versioned TinyTeX bundle in texlive.toml) and the USGS
LaTeX style into .texlive/ in the project root. Does nothing if the install
matches the pins and this script.
"""

import hashlib
import json
import platform
import shutil
import subprocess
import sys
import tarfile
import time
import tomllib
import urllib.request
import zipfile
from os import environ, pathsep
from pathlib import Path

PROJ_ROOT_PATH = Path(__file__).resolve().parents[1]
PINS_PATH = Path(__file__).with_name("texlive.toml")
TEXLIVE_PATH = PROJ_ROOT_PATH / ".texlive"
TEXDIR = TEXLIVE_PATH / "texlive"
USGSLATEX_PATH = TEXLIVE_PATH / "usgslatex"
STAMP_PATH = TEXDIR / "install.sha256"
TINYTEX_RELEASES = "https://github.com/rstudio/tinytex-releases/releases/download"


def tl_platform() -> str:
    if sys.platform == "win32":
        return "windows"
    if sys.platform == "darwin":
        return "universal-darwin"
    arch = {"amd64": "x86_64", "arm64": "aarch64"}.get(
        platform.machine().lower(), platform.machine().lower()
    )
    return f"{arch}-linux"


def sha256(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(url: str, path: Path, digest: str):
    """Download a file unless it is present with the given sha256."""
    if path.is_file() and sha256(path) == digest:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_suffix(path.suffix + ".part")
    for attempt in range(1, 4):
        try:
            with urllib.request.urlopen(url) as resp, part.open("wb") as out:
                shutil.copyfileobj(resp, out)
            break
        except OSError:
            part.unlink(missing_ok=True)
            if attempt == 3:
                raise
            time.sleep(2 * attempt)
    part.replace(path)
    if sha256(path) != digest:
        path.unlink()
        sys.exit(f"sha256 mismatch: {url}")


def extract(archive_path: Path, dest: Path):
    """Extract a TinyTeX archive (.tar.xz or .zip) into dest."""
    staging = TEXLIVE_PATH / "extract"
    shutil.rmtree(staging, ignore_errors=True)
    staging.mkdir(parents=True, exist_ok=True)
    if archive_path.suffix == ".zip":
        with zipfile.ZipFile(archive_path) as z:
            z.extractall(staging)
    else:
        with tarfile.open(archive_path, "r:xz") as t:
            t.extractall(staging, filter="tar")
    (root,) = staging.iterdir()
    shutil.rmtree(dest, ignore_errors=True)
    root.rename(dest)
    shutil.rmtree(staging, ignore_errors=True)


def checkout_usgslatex(rev: str) -> bool:
    """Ensure usgslatex is checked out at rev. Return True if it changed."""
    git = ["git", "-C", str(USGSLATEX_PATH)]
    if not USGSLATEX_PATH.is_dir():
        url = "https://github.com/MODFLOW-ORG/usgslatex"
        subprocess.run(["git", "clone", "-q", url, str(USGSLATEX_PATH)], check=True)
    else:
        head = subprocess.run(
            [*git, "rev-parse", "HEAD"], capture_output=True, text=True
        )
        if head.returncode == 0 and head.stdout.strip() == rev:
            return False
    if subprocess.run([*git, "checkout", "-q", rev]).returncode:
        subprocess.run([*git, "fetch", "-q", "origin", rev], check=True)
        subprocess.run([*git, "checkout", "-q", rev], check=True)
    return True


def tl_env() -> dict[str, str]:
    return environ | {"PATH": f"{bin_path()}{pathsep}{environ['PATH']}"}


def enable_font_maps():
    env = tl_env()
    updmap = shutil.which("updmap-sys", path=env["PATH"])
    for font_map in ["funivers.map", "timesnew.map"]:
        subprocess.run(
            [updmap, "--quiet", "--enable", f"Map={font_map}"], check=True, env=env
        )


def install(pins: dict):
    arch = tl_platform()
    asset = pins["assets"].get(arch)
    if asset is None:
        sys.exit(f"unsupported platform: {arch}")

    url = f"{TINYTEX_RELEASES}/{pins['version']}/{asset['name']}"
    archive_path = TEXLIVE_PATH / asset["name"]
    print(f"Downloading {asset['name']}")
    fetch(url, archive_path, asset["sha256"])

    print(f"Extracting TeX Live into {TEXDIR}")
    extract(archive_path, TEXDIR)

    # usgslatex as the home tree, its font maps on the map search path;
    # the first definition of a variable wins
    cnf_path = TEXDIR / "texmf.cnf"
    lines = cnf_path.read_text().splitlines() if cnf_path.is_file() else []
    cnf_path.write_text(
        "".join(
            f"{line}\n"
            for line in lines
            if not line.startswith(("TEXMFHOME", "TEXFONTMAPS"))
        )
        + "TEXMFHOME = $SELFAUTOPARENT/../usgslatex/usgsLaTeX\n"
        + "TEXFONTMAPS = $TEXMFDOTDIR;$TEXMF/fonts/map/{$progname,pdftex,dvips,}//;"
        + "$TEXMFHOME/dvips\n"
    )

    if packages := pins["packages"]:
        env = tl_env()
        tlmgr = shutil.which("tlmgr", path=env["PATH"])
        print(f"Installing {len(packages)} extra TeX Live packages")
        for cmd in ([tlmgr, "update", "--self"], [tlmgr, "install", *packages]):
            for attempt in range(1, 4):
                try:
                    subprocess.run(cmd, check=True, env=env)
                    break
                except subprocess.CalledProcessError:
                    if attempt == 3:
                        raise
                    time.sleep(5 * attempt)

    enable_font_maps()
    archive_path.unlink(missing_ok=True)
    STAMP_PATH.write_text(stamp(pins))


def bin_path() -> Path:
    return TEXDIR / "bin" / tl_platform()


def stamp(pins: dict) -> str:
    """Hash of the TeX Live pins and this script, to tell if the install is current."""
    tex_pins = {
        "version": pins["version"],
        "assets": pins["assets"],
        "packages": pins["packages"],
    }
    pins_hash = hashlib.sha256(
        json.dumps(tex_pins, sort_keys=True).encode()
    ).hexdigest()
    return f"{pins_hash}\n{sha256(Path(__file__))}\n"


def main():
    pins = tomllib.loads(PINS_PATH.read_text())
    usgslatex_updated = checkout_usgslatex(pins["usgslatex"])
    if STAMP_PATH.is_file() and STAMP_PATH.read_text() == stamp(pins):
        if usgslatex_updated:
            enable_font_maps()
        print(f"TeX Live in {TEXDIR} is up to date")
    else:
        install(pins)
    print(f"TeX Live binaries: {bin_path()}")


if __name__ == "__main__":
    main()
