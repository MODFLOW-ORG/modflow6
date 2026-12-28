"""
Install the TeX Live pinned in texlive.toml, and the USGS LaTeX style, into
.texlive/ in the project root. Does nothing if the install matches the pins
and this script.

Every download is checked against a sha512: the package database and the
installer against the pins, each package archive against the database.
"""

import hashlib
import platform
import shutil
import subprocess
import sys
import tomllib
import zipfile
from os import environ, pathsep
from pathlib import Path

PROJ_ROOT_PATH = Path(__file__).resolve().parents[1]
PINS_PATH = Path(__file__).with_name("texlive.toml")
TEXLIVE_PATH = PROJ_ROOT_PATH / ".texlive"
TEXDIR = TEXLIVE_PATH / "texlive"
USGSLATEX_PATH = TEXLIVE_PATH / "usgslatex"
STAMP_PATH = TEXDIR / "install.sha512"

# packages the installer adds to any scheme
INSTALLER_PACKAGES = [
    "00texlive.installation",
    "00texlive.config",
    "texlive.infra",
    "texlive-scripts",
    "kpathsea",
    "hyphen-base",
    "tex-ini-files",
]


def tl_platform() -> str:
    if sys.platform == "win32":
        return "windows"
    if sys.platform == "darwin":
        return "universal-darwin"
    arch = {"amd64": "x86_64", "arm64": "aarch64"}.get(
        platform.machine().lower(), platform.machine().lower()
    )
    return f"{arch}-linux"


def sha512(path: Path) -> str:
    return hashlib.sha512(path.read_bytes()).hexdigest()


def fetch(url: str, path: Path, digest: str):
    """Download a file unless it is present with the given sha512."""
    if path.is_file() and sha512(path) == digest:
        return
    # the snapshot host serves curl, but not Python's HTTP clients
    subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", str(path), url], check=True)
    if sha512(path) != digest:
        path.unlink()
        sys.exit(f"sha512 mismatch: {url}")


def parse_tlpdb(path: Path) -> dict[str, dict]:
    """Map package names to their dependencies and archive sha512."""
    db, pkg = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition(" ")
        if key == "name":
            pkg = db[value] = {"depend": [], "sha512": None}
        elif key == "depend":
            pkg["depend"].append(value)
        elif key == "containerchecksum":
            pkg["sha512"] = value
    return db


def closure(db: dict[str, dict], packages: list[str], arch: str) -> set[str]:
    """Packages and their dependencies, with binaries for the platform."""
    seen, todo = set(), list(packages)
    while todo:
        pkg = todo.pop().replace(".ARCH", f".{arch}")
        if pkg in seen or pkg not in db:
            continue
        seen.add(pkg)
        todo += db[pkg]["depend"]
    return seen


def checkout_usgslatex(rev: str):
    git = ["git", "-C", str(USGSLATEX_PATH)]
    if not USGSLATEX_PATH.is_dir():
        url = "https://github.com/MODFLOW-ORG/usgslatex"
        subprocess.run(["git", "clone", "-q", url, str(USGSLATEX_PATH)], check=True)
    if subprocess.run([*git, "checkout", "-q", rev]).returncode:
        subprocess.run([*git, "fetch", "-q", "origin", rev], check=True)
        subprocess.run([*git, "checkout", "-q", rev], check=True)


def install(pins: dict):
    arch = tl_platform()
    repo_path = TEXLIVE_PATH / "repository"
    archive_path = repo_path / "archive"
    archive_path.mkdir(parents=True, exist_ok=True)
    (repo_path / "tlpkg").mkdir(exist_ok=True)

    # local partial repository: the pinned database and the archives we need
    tlpdb_path = repo_path / "tlpkg" / "texlive.tlpdb"
    url = pins["repository"]
    fetch(f"{url}/tlpkg/texlive.tlpdb", tlpdb_path, pins["tlpdb_sha512"])
    # tlmgr reads the database's checksum file even when not verifying
    tlpdb_path.with_suffix(".tlpdb.sha512").write_text(
        f"{pins['tlpdb_sha512']}  texlive.tlpdb\n"
    )
    db = parse_tlpdb(tlpdb_path)
    packages = ["scheme-infraonly", *INSTALLER_PACKAGES, *pins["packages"]]
    if arch == "windows":
        # install-tl adds these on Windows, outside the dependency graph
        packages += ["tlperl.windows", "tlgs.windows"]
    missing = [p for p in packages if p not in db]
    if missing:
        sys.exit(f"not in the TeX Live database: {missing}")
    needed = sorted(closure(db, packages, arch))
    print(f"Fetching {len(needed)} TeX Live packages for {arch}")
    for pkg in needed:
        if digest := db[pkg]["sha512"]:
            name = f"{pkg}.tar.xz"
            fetch(f"{url}/archive/{name}", archive_path / name, digest)

    zip_path = TEXLIVE_PATH / "install-tl.zip"
    fetch(f"{url}/install-tl.zip", zip_path, pins["installer_sha512"])
    installer_path = TEXLIVE_PATH / "installer"
    shutil.rmtree(installer_path, ignore_errors=True)
    with zipfile.ZipFile(zip_path) as z:
        z.extractall(installer_path)
    (installer_dir,) = installer_path.iterdir()

    profile_path = TEXLIVE_PATH / "texlive.profile"
    profile_path.write_text(
        "\n".join(
            [
                "selected_scheme scheme-infraonly",
                f"TEXDIR {TEXDIR.as_posix()}",
                *(
                    f"{var} {(TEXDIR / sub).as_posix()}"
                    for var, sub in [
                        ("TEXMFLOCAL", "texmf-local"),
                        ("TEXMFSYSVAR", "texmf-var"),
                        ("TEXMFSYSCONFIG", "texmf-config"),
                        ("TEXMFVAR", "texmf-var"),
                        ("TEXMFCONFIG", "texmf-config"),
                    ]
                ),
                f"binary_{arch} 1",
                "instopt_adjustpath 0",
                "instopt_adjustrepo 0",
                "instopt_letter 1",
                "tlpdbopt_autobackup 0",
                "tlpdbopt_desktop_integration 0",
                "tlpdbopt_file_assocs 0",
                "tlpdbopt_w32_multi_user 0",
                "tlpdbopt_install_docfiles 0",
                "tlpdbopt_install_srcfiles 0",
            ]
        )
        + "\n"
    )

    # the archives are verified above, so skip the installer's gpg check
    if arch == "windows":
        install_tl = [str(installer_dir / "install-tl-windows.bat")]
    else:
        install_tl = ["perl", str(installer_dir / "install-tl")]
    options = ["-no-interaction", "-no-verify-downloads"]
    shutil.rmtree(TEXDIR, ignore_errors=True)
    subprocess.run(
        [*install_tl, *options, "-profile", profile_path, "-repository", repo_path],
        check=True,
    )

    # usgslatex as the home tree, its font maps on the map search path;
    # the first definition of a variable wins
    cnf_path = TEXDIR / "texmf.cnf"
    lines = cnf_path.read_text().splitlines()
    cnf_path.write_text(
        "".join(f"{line}\n" for line in lines if not line.startswith("TEXMFHOME"))
        + "TEXMFHOME = $SELFAUTOPARENT/../usgslatex/usgsLaTeX\n"
        + "TEXFONTMAPS = $TEXMFDOTDIR;$TEXMF/fonts/map/{$progname,pdftex,dvips,}//;"
        + "$TEXMFHOME/dvips\n"
    )

    env = environ | {"PATH": f"{bin_path()}{pathsep}{environ['PATH']}"}

    def run(*args):
        subprocess.run(list(args), check=True, env=env)

    tlmgr = shutil.which("tlmgr", path=env["PATH"])
    run(
        tlmgr,
        "--repository",
        repo_path,
        "--verify-repo=none",
        "install",
        *pins["packages"],
    )
    updmap = shutil.which("updmap-sys", path=env["PATH"])
    run(updmap, "--quiet", "--enable", "Map=funivers.map")
    run(updmap, "--quiet", "--enable", "Map=timesnew.map")

    for path in [repo_path, installer_path, zip_path, profile_path]:
        if path.is_dir():
            shutil.rmtree(path)
        else:
            path.unlink()
    STAMP_PATH.write_text(stamp())


def bin_path() -> Path:
    return TEXDIR / "bin" / tl_platform()


def stamp() -> str:
    """Hashes of the pins and this script, to tell if the install is current."""
    return f"{sha512(PINS_PATH)}\n{sha512(Path(__file__))}\n"


def main():
    pins = tomllib.loads(PINS_PATH.read_text())
    checkout_usgslatex(pins["usgslatex"])
    if STAMP_PATH.is_file() and STAMP_PATH.read_text() == stamp():
        print(f"TeX Live in {TEXDIR} is up to date")
    else:
        install(pins)
    print(f"TeX Live binaries: {bin_path()}")


if __name__ == "__main__":
    main()
