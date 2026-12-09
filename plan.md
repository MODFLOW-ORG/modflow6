# Plan: PRT IDOMAIN subset on top of #2986

- Branch: `prt-idomain-subset` (#2931)
- Related: issue [#2962](https://github.com/MODFLOW-ORG/modflow6/issues/2962),
  discussion [#2420](https://github.com/MODFLOW-ORG/modflow6/discussions/2420),
  PR [#2986](https://github.com/MODFLOW-ORG/modflow6/pull/2986)
  (GWT/GWE IDOMAIN subset)
- This file is removed before #2931 merges.

#2986 adds generic GWF-to-model grid mapping to the base flow model interface
(FMI), which PRT's FMI extends. This branch builds its own PRT-only maps and
should instead use #2986's. Work starts after two things merge, in order: the
`ModelCouplingType` refactor of the exchanges (no behavior change, agreed in
the #2986 thread), then #2986 rebased onto it.

## Current state of the branch

The GWF-PRT exchange check is relaxed from "IDOMAIN identical" to "PRT IDOMAIN
is a subset of GWF IDOMAIN", and `check_and_map_domains` (in `exg_ar`) builds
PRT-to-GWF node and connection maps. Two defects remain, and the test does not
expose the first.

Defect 1, inconsistent numbering. FMI still points at GWF-sized arrays in GWF
numbering. Some read sites translate (the `fmi_ad` dry/rewet loop, the storage
gather in `accumulate_flows`, `get_gwfflowja`), others do not: `gwfsat(ic)` is
read with a PRT node number in `MethodDis.f90`, `MethodDisv.f90`,
`MethodModel.f90` and `prt-prp.f90`. When PRT excludes any cell other than the
last, numbering diverges and these read the wrong cell. `prtexg01idmu` excludes
only the last node, so the bug is masked.

Defect 2, dropped boundary flow. A PRT cell next to a cell active in GWF but
excluded from PRT has no PRT connection across that face. GWF's flow across it
is lost, so the cell's velocity field is not mass-consistent, and a particle
may stop inside the cell (`TERM_NO_EXITS`) instead of reaching the cut.

## What #2986 provides

In the base FMI (`FlowModelInterface.f90`):

- A mapped mode flag and maps from this model's nodes and connections to GWF's,
  and from GWF nodes back (zero if excluded).
- The GWF connections dropped from each node, in CSR form, including vertical
  pass-through cases.
- Routines that wire GWF flowja, head/sat/spdis and storage. In mapped mode FMI
  owns model-sized arrays and keeps pointers to the GWF source arrays; otherwise
  it points at GWF arrays as before.
- A per-step refill of those arrays through the maps, which also remaps each
  GWF boundary package's nodelist (`PackageBudget`; excluded cells get zero and
  are skipped).

In `tsp.f90`, `check_gwf_domain` checks grid type and shape, per-cell geometry
and the subset rule, then builds the maps. It runs in the exchange's `exg_df`
because `fmi_ar` sizes arrays based on whether the grid is mapped.

## Expected changes to #2986 before it merges

- Stale flows: the GWT-GWT interface model syncs FMI arrays before the per-step
  refill, so with a reduced domain it sees the previous step's flows. The
  coupling refactor moves the refill into an exchange transfer called from
  `prepareSolve`. `ExplicitSolution` has its own `prepareSolve`, so GWF-PRT can
  use the same hook. Step 4 follows wherever the refill ends up.
- BUY/VSC index transport arrays with GWF node numbers. TSP only.
- Boundary handling moves to SSM: FMI registers one boundary entry per excluded
  connection in the GWF package list, SSM applies its default rule, and the
  DOMAIN-BOUNDARY term goes away. See step 5.
- A cell that is IDOMAIN -1 in GWF and 0 in the transport model becomes an input
  error.
- Docs state the reduced domain is supported only with exchange coupling. #3309
  already rejects FMI file input whose grid differs from the model's.

## Plan

1. Rebase onto `develop` after #2986 merges. Remove `check_and_map_domains`,
   `get_gwfflowja`, the PRT map arrays, the translations in `fmi_ad` and
   `accumulate_flows`, and the `MethodDis.f90`/`MethodDisv.f90` edits.
   `test_prt_exg.py` reverts to `develop` except for the error case.

2. Move the generic part of `check_gwf_domain` (shape, geometry, subset,
   early return for identical connectivity, building the maps) from `tsp.f90`
   into the base FMI so PRT and TSP share it. TSP keeps its APT check after the
   call. Messages name the model type, exchange name and file.

3. In `exg-gwfprt.f90`:
   - `exg_df`: run the shared check and mapping, then wire flowja through the
     base FMI routine. This must happen before `prt_ar` so FMI allocates
     PRT-sized arrays.
   - `exg_ar`: drop the node-count and IDOMAIN-equality checks; wire state and
     storage through the base FMI routines. PRT never reads `gwfceltyp`; wire
     it only when not mapped.
   - Pass the mapped flag when wiring GWF boundary packages.

4. In `prt-fmi.f90` `fmi_ad`, refill mapped arrays first, before the
   dry/rewet loop and `accumulate_flows`, as `tsp-fmi.f90` does. All FMI arrays
   and package nodelists are then in PRT numbering, which fixes Defect 1 with no
   changes to the tracking methods or PRP.

5. Fix Defect 2 by assigning each dropped connection's flow to the matching
   face of the PRT cell:
   - Store the face index of each dropped connection on `PrtFmiType`, computed
     in `exg_df` from GWF user node numbers. DIS: same layer gives W/N/E/S as in
     `MethodDis%load_cell_neighbors`; lower layer is the bottom face, upper the
     top. DISV: shared vertices for lateral faces, layer comparison for
     vertical, as in `MethodDisv%load_cell_neighbors`.
   - In `accumulate_flows`, add each dropped connection's GWF flow to
     `BoundaryFlows` at that face. Do not mark it as an IFLOWFACE boundary
     face.
   - The cell's velocity field then matches GWF. A particle reaching a cut face
     has no PRT neighbor there and terminates `TERM_BOUNDARY` at the face
     (verified by reading `pass_dis`/`pass_disv`, not yet by running).
   - With #2986's SSM rework the dropped connections arrive as a package in the
     GWF package list. `accumulate_flows` would treat them as distributed
     sources and sinks, so skip that package in the generic loop and assign its
     entries to faces as above. One entry per connection keeps inflow and
     outflow separate, which per-face assignment needs.
   - Rejected: adding the net cross-cut flow to the cell's distributed flow.
     It spreads face flow uniformly over the cell, so particles can stop inside
     the cell instead of at the cut. No PRT budget term is needed.

6. Tests in a new `autotest/test_prt_idomain_subset.py`, modeled on #2986's:
   - DIS case excluding an interior block, so PRT numbering is offset after it.
     Particles that avoid the block match a full-domain run, and excluded cells
     produce no track output. Confirm it fails before step 4 and passes after.
   - Particles crossing the cut terminate `TERM_BOUNDARY` at the cut face, where
     the full-domain run crosses it.
   - DISV variant.
   - Transient with storage, and a boundary package with cells both excluded
     and in the offset region.
   - Error case: PRT active where GWF is inactive.
   - Vertical pass-through, matching #2986's final behavior.
   - PRP release into a cell excluded from PRT already fails PRT's own IDOMAIN
     check; note this in a test.

7. Docs and notes:
   - IDOMAIN descriptions in `prt-dis.dfn` and `prt-disv.dfn`: the PRT domain
     may be a subset of the GWF domain, with exchange coupling only. Word it
     like #2986's GWT/GWE sentence; regenerate.
   - `doc/mf6io/prt/fmi.tex`: particles reaching the edge of a reduced domain
     terminate there.
   - Release note in `doc/ReleaseNotes/items/`, replacing the `develop.toml`
     entry.
   - fprettify touched Fortran, ruff the test.

## Why this problem exists

PRT holds pointers to the complete GWF arrays, so the flow data is visible.
What it lacks is addressability. The tracking engine works only with PRT's own
discretization, whose nodes and connections derive from PRT's IDOMAIN. A cell
or connection that IDOMAIN excludes has no index in PRT's grid, so no tracking
loop visits it and no PRT-sized array has a slot for it.

Two implementation choices cause this:

1. IDOMAIN is overloaded. IDOMAIN 0 means "produce no results here" (what the
   user wants), "renumber the grid without this cell", and "present a no-flow
   boundary to neighbors". MT3DMS's ICBUND carried only the first meaning and
   left the grid whole.

2. PRT depends only on its own grid and FMI arrays, because it must also run
   from GWF budget and grid files with no live GWF model. The exchange attaches
   live GWF data to that structure rather than letting PRT use GWF's
   connectivity. When the IDOMAINs differ, the connection graphs differ, and the
   maps can only bridge connections present in both.

Tracking through excluded cells on GWF's field while only suppressing output
would mean iterating GWF's connectivity behind a separate mask, reintroducing
ICBUND semantics. That is a much larger change, and the file-input path has no
GWF grid to borrow. It is also probably not what users want: for "I only care
about this sub-region", stopping particles at the boundary is the expected
result. The real defect is that the last step, inside the boundary cell, uses a
mass-inconsistent velocity field. Step 5 fixes that.

## Follow-ups

- Reduced PRT domain with FMI file input stays unsupported, as for TSP.
- `gwfceltyp` wiring in `exg-gwfprt.f90` is unused by PRT and could be removed
  separately.
