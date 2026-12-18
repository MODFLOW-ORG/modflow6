import argparse
import re
import textwrap
from collections import Counter
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from pprint import pprint

from filters import Filters
from jinja2 import Environment, FileSystemLoader
from modflow_devtools.dfn import Dfn

MF6_LENVARNAME = 16
F90_LINELEN = 82
PROJ_ROOT_PATH = Path(__file__).parents[3]
TEMPLATES_PATH = Path(__file__).parents[1] / "templates"
DEFAULT_DFNS_PATH = Path(__file__).parents[1] / "dfns.txt"
DFN_PATH = PROJ_ROOT_PATH / "doc" / "mf6io" / "mf6ivar" / "dfn"
SRC_PATH = PROJ_ROOT_PATH / "src"
IDM_PATH = SRC_PATH / "Idm"


_BASE_TYPE_MAP = {
    "double precision": "DOUBLE",
    "integer": "INTEGER",
    "keyword": "KEYWORD",
    "string": "STRING",
}


def _normalize_type(t_raw: str, shape_str: str, ndim: int, aggregate: bool) -> str:
    """Map a raw DFN type string to its IDM Fortran representation."""
    if aggregate:
        return t_raw.upper()
    t_lower = t_raw.lower()
    if t_lower in _BASE_TYPE_MAP:
        t = _BASE_TYPE_MAP[t_lower]
        if shape_str and t in ("DOUBLE", "INTEGER"):
            t = f"{t}{ndim}D"
        return t
    return t_raw.upper()


def _wrap_f90_content(raw: str, max_width: int = 60) -> str:
    """Wrap a string for use in a Fortran string literal.

    Returns the raw text split into newline-separated segments, each at
    most ``max_width`` characters wide.  The ``| value`` Jinja filter
    detects the embedded newlines and emits ``// &`` string concatenation
    so that the generated Fortran source lines stay within the project
    line-length limit.  Single-segment strings are returned as-is.
    """
    llist = textwrap.wrap(raw, max_width)
    if not llist:
        return ""
    if len(llist) == 1:
        return llist[0]
    # Preserve the inter-word space at each line break: the space between
    # the last word of one segment and the first word of the next is dropped
    # by textwrap.wrap, so add it back as a trailing space on each non-last
    # segment.  The | value filter will join quoted segments with //.
    parts = [ln + " " for ln in llist[:-1]] + [llist[-1]]
    return "\n".join(parts)


@dataclass
class Param:
    """Represents a single input parameter definition from a DFN file."""

    component: str
    subcomponent: str
    block: str
    tag: str
    fortran_var: str
    type: str
    shape: str
    longname: str
    required: bool
    developmode: bool
    in_record: bool
    tagged: bool
    preserve_case: bool
    layered: bool
    timeseries: bool
    aggregate: bool = False
    block_variable: bool = False
    block_qualified: bool = False

    @property
    def varname(self) -> str:
        """Full Fortran variable name for this parameter definition."""
        if self.block_qualified and self.block.upper() != "PERIOD":
            return (
                f"{self.component.lower()}"
                f"{self.subcomponent.lower()}"
                f"_{self.block.lower()}"
                f"_{self.fortran_var.lower()}"
            )
        return (
            f"{self.component.lower()}"
            f"{self.subcomponent.lower()}"
            f"_{self.fortran_var.lower()}"
        )

    @property
    def found_name(self) -> str:
        """Field name used in the ParamFoundType derived type."""
        if self.block_qualified and self.block.upper() != "PERIOD":
            return f"{self.block.lower()}_{self.fortran_var.lower()}"
        return self.fortran_var.lower()


@dataclass
class Block:
    """Represents an input block from a DFN file."""

    name: str
    required: bool
    aggregate: bool
    block_var: bool
    block_var_tag: str = ""


@dataclass
class DfnFile:
    """Parsed representation of a DFN file."""

    component: str
    subcomponent: str
    multi_package: bool
    is_advanced: bool
    developmode: bool
    subpackages: list
    params: list  # all params, excluding PERIOD block variables
    blocks: list

    @property
    def param_definitions(self) -> list:
        """Non-aggregate params for param_definitions array."""
        return [p for p in self.params if not p.aggregate]

    @property
    def aggregate_definitions(self) -> list:
        """Aggregate params for aggregate_definitions array."""
        return [p for p in self.params if p.aggregate]


def parse_dfn(dfnfspec: Path, common: dict | None = None) -> DfnFile:
    """Parse a DFN file into a DfnFile object."""
    component, subcomponent = dfnfspec.stem.upper().split("-")

    # Pre-scan for multi_package, is_advanced, and mf6 header attributes.
    # _load_v1_flat only captures "# flopy ..." comments, not "# mf6 ...".
    multi_package = False
    is_advanced = False
    pkg_developmode = False
    subpackages = []
    for line in dfnfspec.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not stripped.startswith("#"):
            continue
        if "flopy multi-package" in stripped:
            multi_package = True
        elif "package-type advanced-stress-package" in stripped:
            is_advanced = True
        elif stripped == "# mf6 developmode":
            pkg_developmode = True
        elif "mf6 subpackage" in stripped:
            sp = stripped.replace("# mf6 subpackage", "").strip().upper()
            subpackages.append(sp.ljust(16))

    if not subpackages:
        subpackages = [" " * 16]

    # Parse variable entries using modflow_devtools
    with dfnfspec.open(encoding="utf-8") as f:
        flat, _ = Dfn._load_v1_flat(f, common=common)

    # Parameters marked "removed" stay in the DFN for the documentation's
    # table of removals but are left out of the definitions, so the loader
    # rejects them as unknown input.
    removed = {
        (vd.get("block", "").upper(), vd["name"].upper())
        for vd in flat.values(multi=True)
        if vd.get("removed", "")
    }

    def _drop_removed_members(t_raw: str, block_upper: str) -> str:
        """Drop removed members from a record, recarray or keystring type."""
        words = t_raw.split()
        if not words or words[0].lower() not in ("record", "recarray", "keystring"):
            return t_raw
        members = [w for w in words[1:] if (block_upper, w.upper()) not in removed]
        return " ".join([words[0], *members])

    # Map each recarray/keystring block to its own member column names, so a
    # member's shape can be checked against its siblings (see ragged-shape
    # detection below) without a separate parsing pass.
    block_recarray_members: dict[str, set] = {}
    for vd in flat.values(multi=True):
        t = (vd.get("type") or "").lower()
        if t.startswith("recarray") or t.startswith("keystring"):
            # a block may define more than one (e.g. MAW's PERIOD has both a
            # recarray and a keystring) -- union, don't overwrite
            block_upper = vd.get("block", "").upper()
            block_recarray_members.setdefault(block_upper, set()).update(
                m.upper() for m in t.split()[1:]
            )

    # A string with mf6dimension linelength is the last column the loader
    # reads; it holds the rest of the line, including the text of any members
    # after it, which get no column of their own. Those members must be
    # optional.
    by_name = {
        (vd.get("block", "").upper(), vd["name"].upper()): vd
        for vd in flat.values(multi=True)
    }
    for vd in flat.values(multi=True):
        block_upper = vd.get("block", "").upper()
        words = _drop_removed_members(vd.get("type", ""), block_upper).split()
        if not words or words[0].lower() not in ("recarray", "keystring"):
            continue
        members = [by_name.get((block_upper, m.upper()), {}) for m in words[1:]]
        for i, mvd in enumerate(members):
            if mvd.get("mf6dimension", "").lower() != "linelength":
                continue
            if not mvd.get("type", "").lower().startswith("string"):
                raise ValueError(
                    f"{component}-{subcomponent} {mvd['name'].upper()}: "
                    "'mf6dimension linelength' requires type string"
                )
            for nvd in members[i + 1 :]:
                if nvd.get("optional", "").lower() != "true":
                    raise ValueError(
                        f"{component}-{subcomponent} {vd['name'].upper()}: "
                        f"member {nvd.get('name', '?').upper()} follows "
                        f"linelength string {mvd['name'].upper()} and is "
                        "not optional; it gets no column of its own"
                    )

    # Track blocks in DFN order
    block_names_ordered = []
    block_data = {}  # blockname -> tracking dict

    params = []

    for vd in flat.values(multi=True):
        blockname = vd.get("block", "")
        if not blockname:
            continue

        blockname_upper = blockname.upper()

        if blockname_upper not in block_data:
            block_names_ordered.append(blockname_upper)
            block_data[blockname_upper] = {
                "required_l": [],
                "has_block_var": False,
                "block_var_tag": "",
                "is_aggregate": False,
                "aggregate_required": False,
            }

        is_block_variable = vd.get("block_variable", "").lower() == "true"
        if is_block_variable:
            block_data[blockname_upper]["has_block_var"] = True
            # the loader reads the PERIOD block number itself
            if blockname_upper == "PERIOD":
                continue
            # other block variables are defined like any other param, and
            # the block records which one it is
            block_data[blockname_upper]["block_var_tag"] = vd["name"].upper()

        vn = vd["name"].upper()
        if (blockname_upper, vn) in removed:
            continue
        mf6vn = vd["mf6internal"].upper() if "mf6internal" in vd else vn
        # sanitize: hyphens are not valid in Fortran identifiers
        mf6vn = mf6vn.replace("-", "_")

        t_raw = _drop_removed_members(vd.get("type", ""), blockname_upper)
        aggregate_t = t_raw.lower().startswith("recarray") or t_raw.lower().startswith(
            "keystring"
        )

        # Shape processing
        shape = vd.get("shape", "")
        mf6dimension = vd.get("mf6dimension", "")
        if shape and mf6dimension:
            raise ValueError(
                f"{component}-{subcomponent} {vn}: 'shape' and "
                "'mf6dimension' are mutually exclusive"
            )
        # mf6dimension is a scalar dependency, not an array shape
        shape_is_mf6dimension = bool(mf6dimension)
        if mf6dimension:
            shape = mf6dimension
        if component.upper() == "EXG" and vn in ("CELLIDM1", "CELLIDM2"):
            shape = "(ncelldim)"
        # Some shapes are expressions the generic tokenizer below would
        # mangle (e.g. "sum(nlakeconn)" -> "SUMNLAKECONN"), so detect them
        # first.
        shape_inner = shape.strip()
        if shape_inner.startswith("(") and shape_inner.endswith(")"):
            shape_inner = shape_inner[1:-1]
        sum_match = re.fullmatch(r"sum\(\s*(\w+)\s*\)", shape_inner, re.IGNORECASE)
        nested_match = re.fullmatch(r"(\w+)\(\s*(\w+)\s*\)", shape_inner, re.IGNORECASE)
        # Ragged iff the inner name is a sibling column (SFR's IC:
        # ncon(ifno)) -- looked up by that row's value, not row position, so
        # no shape variable can express it. A bare ref with no nesting
        # (DISV's ICVERT: ncvert) is the already-handled row-position case.
        ragged_match = (
            nested_match
            and not sum_match
            and nested_match.group(2).upper()
            in block_recarray_members.get(blockname_upper, set())
        )
        if sum_match:
            # Keep "SUM(...)" literal in the generated shape -- the loader
            # pattern-matches it at load time -- so skip the tokenizer below.
            shape = f"SUM({sum_match.group(1).upper()})"
        else:
            if ragged_match:
                # Per-row variable-length column; loader reads to end of
                # record instead of a fixed width.
                shape = "(:)"
            shape = shape.replace("(", "").replace(")", "").replace(",", "").upper()
        if mf6vn == "AUXVAR":
            if shape == "NCOL*NROW; NCPL":
                shape = "NAUX NCPL"
            elif shape == "NODES":
                shape = "NAUX NODES"
        elif shape == "NCOL*NROW; NCPL":
            shape = "NCPL"
        shapelist = shape.strip().split() if shape.strip() else []
        ndim = len(shapelist)
        shape_str = " ".join(shapelist)

        t = _normalize_type(
            t_raw, "" if shape_is_mf6dimension else shape_str, ndim, aggregate_t
        )
        if len(t) > 60:
            t = _wrap_f90_content(t, max_width=60)

        # Longname wrapping
        longname = ""
        if vd.get("longname"):
            raw = vd["longname"].replace("'", "")
            longname = _wrap_f90_content(raw, max_width=60)

        required = vd.get("optional", "").lower() != "true"
        # dev_ variables are developer switches, unavailable in release builds
        developmode = vd.get("developmode", "").lower() == "true" or vn.startswith(
            "DEV_"
        )
        in_record = vd.get("in_record", "").lower() == "true"
        # a parameter is preceded by its tag name unless tagged is false
        tagged = vd.get("tagged", "").lower() != "false"
        preserve_case = vd.get("preserve_case", "").lower() == "true"
        layered = vd.get("layered", "").lower() == "true"
        timeseries = vd.get("time_series", "").lower() == "true"

        param = Param(
            component=component,
            subcomponent=subcomponent,
            block=blockname_upper,
            tag=vn,
            fortran_var=mf6vn,
            type=t,
            shape=shape_str,
            longname=longname,
            required=required,
            developmode=developmode,
            in_record=in_record,
            tagged=tagged,
            preserve_case=preserve_case,
            layered=layered,
            timeseries=timeseries,
            aggregate=aggregate_t,
        )
        params.append(param)

        # Update block tracking
        if aggregate_t:
            block_data[blockname_upper]["is_aggregate"] = True
            block_data[blockname_upper]["aggregate_required"] = required
        elif not in_record:
            block_data[blockname_upper]["required_l"].append(required)

    # Prepend OPTIONS block if not already present
    if block_names_ordered and "OPTIONS" not in block_names_ordered:
        block_names_ordered.insert(0, "OPTIONS")
        block_data["OPTIONS"] = {
            "required_l": [],
            "has_block_var": False,
            "block_var_tag": "",
            "is_aggregate": False,
            "aggregate_required": False,
        }

    # --- Keystring member expansion ---
    # For blocks containing a keystring param, only the keystring placeholder
    # itself (e.g. MAWSETTING, TVKSETTING) is excluded from param_definitions.
    # All keystring member params are retained so the Fortran IDM framework
    # can dispatch them.
    keystring_blocks: set = set()  # blocks that contain a keystring param
    for p in params:
        if p.type.upper().startswith("KEYSTRING"):
            keystring_blocks.add(p.block)

    if keystring_blocks:
        # Collect the keystring placeholder tag(s) to exclude per block
        excl: dict = {}
        for p in params:
            if p.block not in keystring_blocks:
                continue
            if p.type.upper().startswith("KEYSTRING"):
                excl.setdefault(p.block, set()).add(p.tag)

        params = [
            p for p in params if p.aggregate or p.tag not in excl.get(p.block, set())
        ]

    # --- Detect fortran_var collisions and mark block-qualified names ---
    # When the same fortran_var name appears in more than one block, prefix
    # the generated Fortran constant name and ParamFoundType field with the
    # block name to avoid duplicate Fortran identifiers.
    var_counts = Counter(p.fortran_var.upper() for p in params)
    for p in params:
        if var_counts[p.fortran_var.upper()] > 1:
            p.block_qualified = True

    # Build Block objects in DFN order
    blocks = []
    for blockname_upper in block_names_ordered:
        bdata = block_data[blockname_upper]
        if bdata["is_aggregate"]:
            block_required = bdata["aggregate_required"]
        else:
            block_required = any(bdata["required_l"])

        blocks.append(
            Block(
                name=blockname_upper,
                required=block_required,
                aggregate=bdata["is_aggregate"],
                block_var=bdata["has_block_var"],
                block_var_tag=bdata["block_var_tag"],
            )
        )

    return DfnFile(
        component=component,
        subcomponent=subcomponent,
        multi_package=multi_package,
        is_advanced=is_advanced,
        developmode=pkg_developmode,
        subpackages=subpackages,
        params=params,
        blocks=blocks,
    )


def _get_template_env() -> Environment:
    template_loader = FileSystemLoader(str(TEMPLATES_PATH))
    template_env = Environment(
        loader=template_loader,
        trim_blocks=True,
        lstrip_blocks=True,
        keep_trailing_newline=True,
    )
    template_env.filters["value"] = Filters.value
    return template_env


def make_targets(dfn: DfnFile, outdir: PathLike, verbose: bool = False):
    """Generate the Fortran IDM file for a single parsed DfnFile."""
    outdir = Path(outdir)
    template_env = _get_template_env()
    component_idm_template = template_env.get_template("Componentidm.f90.jinja")
    ofname = f"{dfn.component.lower()}-{dfn.subcomponent.lower()}idm.f90"
    ofspec = outdir / ofname
    if verbose:
        print(f"  writing {ofspec}")
    with open(ofspec, "w", newline="\n") as f:
        f.write(component_idm_template.render(dfn=dfn))


def make_all(
    dfn_paths: list,
    outdir: PathLike,
    verbose: bool = False,
):
    """Generate all Fortran IDM and selector source files from a list of DFN paths."""
    outdir = Path(outdir)
    selector_dir = outdir / "selector"
    selector_dir.mkdir(parents=True, exist_ok=True)

    template_env = _get_template_env()
    component_idm_template = template_env.get_template("Componentidm.f90.jinja")
    component_selector_template = template_env.get_template(
        "IdmComponentDfnSelector.f90.jinja"
    )
    selector_template = template_env.get_template("IdmDfnSelector.f90.jinja")

    # Load common variables for description substitution
    common_path = DFN_PATH / "common.dfn"
    common = None
    if common_path.is_file():
        if verbose:
            print(f"  loading {common_path}")
        with common_path.open(encoding="utf-8") as f:
            common, _ = Dfn._load_v1_flat(f)

    # Parse all DFN files
    dfn_files = []
    for path in dfn_paths:
        if verbose:
            print(f"  parsing {path}")
        dfn_files.append(parse_dfn(path, common=common))

    # Write component IDM files
    for dfn in dfn_files:
        ofname = f"{dfn.component.lower()}-{dfn.subcomponent.lower()}idm.f90"
        ofspec = outdir / ofname
        if verbose:
            print(f"  writing {ofspec}")
        with open(ofspec, "w", newline="\n") as f:
            f.write(component_idm_template.render(dfn=dfn))

    # Group DFN files by component, preserving within-component order
    components = {}
    for dfn in dfn_files:
        if dfn.component not in components:
            components[dfn.component] = []
        components[dfn.component].append(dfn)

    # Write component selector files
    for component, packages in components.items():
        ofname = f"Idm{component.title()}DfnSelector.f90"
        ofspec = selector_dir / ofname
        if verbose:
            print(f"  writing {ofspec}")
        with open(ofspec, "w", newline="\n") as f:
            f.write(
                component_selector_template.render(
                    component=component,
                    packages=packages,
                )
            )

    # Write master selector file
    ofspec = selector_dir / "IdmDfnSelector.f90"
    if verbose:
        print(f"  writing {ofspec}")
    with open(ofspec, "w", newline="\n") as f:
        f.write(selector_template.render(components=list(components.keys())))


def _expand_dfns(dfns_arg) -> list:
    """
    Expand DFN file paths, a dfns.txt listing,
    or a directory to a list of DFN Paths.
    """
    if isinstance(dfns_arg, list):
        # Strip whitespace (including \r from Windows line endings) from each path
        paths = [Path(str(p).strip()) for p in dfns_arg]
    elif isinstance(dfns_arg, (str, Path)):
        paths = [Path(str(dfns_arg).strip())]
    else:
        raise TypeError(f"Unexpected type: {type(dfns_arg)}")

    result = []
    for path in paths:
        if path.is_dir():
            result.extend(sorted(path.glob("*.dfn")))
        elif path.is_file() and path.suffix == ".txt":
            # Read list of filenames from text file
            for fname in path.read_text(encoding="utf-8").splitlines():
                fname = fname.strip()
                if fname and not fname.startswith("#"):
                    p = DFN_PATH / fname
                    if p.is_file():
                        result.append(p)
        else:
            # Check if it's a simple filename that needs DFN_PATH prepended
            if len(path.parts) == 1:
                path = DFN_PATH / path
            if path.exists() and path.is_file():
                result.append(path)

    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog="Convert DFN files to Fortran source files",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent(
            """\
            Generate Fortran source code from DFN files. This script
            converts definition (DFN) files to Fortran source files,
            each representing a parameter set for a particular input
            definition. Fortran files generated by this tool provide
            support for simulations, models or packages described by
            the given DFN files. Each DFN file is transformed into a
            corresponding Fortran file with "idm" and the same stem:
            e.g. gwf-ic.dfn becomes gwf-icidm.f90.
            """
        ),
    )
    parser.add_argument(
        "dfn",
        nargs="*",
        default=DEFAULT_DFNS_PATH,
        help="Path(s) to DFN files, a dfns.txt listing, or a directory of DFN files",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        required=False,
        default=IDM_PATH,
        help="The directory to write Fortran source files",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        required=False,
        default=False,
        help="Whether to show verbose output",
    )
    args = parser.parse_args()
    dfn_arg = args.dfn if args.dfn else DEFAULT_DFNS_PATH
    dfn_paths = _expand_dfns(dfn_arg)
    outdir = Path(args.outdir) if args.outdir else Path.cwd()
    verbose = args.verbose

    if verbose:
        print("Generating Fortran source files from DFNs:")
        pprint(dfn_paths)

    make_all(dfn_paths, outdir, verbose=verbose)
