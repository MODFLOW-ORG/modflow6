# MODFLOW 6.9.0 Particle Tracking (PRT) Model Migration Guide

This document describes backward particle tracking, introduced in MODFLOW 6.9.0, along with related input and output changes for PRT models.

This document is not a comprehensive list of changes. See the release notes for a complete list.

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Conceptual framework](#conceptual-framework)
- [Setting up a backward run](#setting-up-a-backward-run)
  - [TDIS and FMI setup](#tdis-and-fmi-setup)
  - [Restrictions and input checks](#restrictions-and-input-checks)
- [Time, periods, and steps](#time-periods-and-steps)
- [Sources, sinks, and recharge](#sources-sinks-and-recharge)
  - [Recharge and IFLOWFACE](#recharge-and-iflowface)
- [Water table behavior](#water-table-behavior)
  - [Particle carried upward through the water table](#particle-carried-upward-through-the-water-table)
  - [Water table falling below a particle between steps](#water-table-falling-below-a-particle-between-steps)
- [Output control, status codes, and API](#output-control-status-codes-and-api)
  - [Options and deprecations](#options-and-deprecations)
  - [Status and event codes](#status-and-event-codes)
  - [Reading track files](#reading-track-files)
  - [BMI and API](#bmi-and-api)
- [Migrating from MODPATH 7](#migrating-from-modpath-7)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Conceptual framework

Backward tracking starts particles at arrival points (such as a well screen, stream, or drain) and traces them against groundwater flow to find where the water entered the model and when it arrived.

PRT treats time differently than MODPATH 7.

MODPATH 7 uses two time scales. MODFLOW simulation time runs forward from `0` to the simulation's end time, while MODPATH tracking time proceeds, forward or backward, from a reference time where tracking time is considered to be `0`. Tracking time increases positively in both directions, so in backward tracking, MP7's time counts up as particles move toward the start of the flow simulation. Release times, stop time, time points, and output times are all in this inverse tracking time, measured from the reference time.

PRT uses a single time scale, the same as the GWF model, along with GWF's stress period and time step numbers. There is no reference time and no separate tracking-time axis. Forward tracking starts at `t = 0` and advances toward `T` (`t` increases). Backward tracking starts at `t = T` and steps back toward `0` (`t` decreases, and `kper` and `kstp` count down). Releasing particles partway through a backward run means specifying `trelease` directly as the GWF model's time. Travel time is thus `t - trelease` forward and `trelease - t` backward.

![Comparison of time concepts in MODPATH 7 and MODFLOW 6 PRT](_images/mf6_9_0_prt_time_concepts.svg)

Within a saturated flow field, a backward path inverts the corresponding forward path except where boundary conditions at the water table break invertibility (see [Water table behavior](#water-table-behavior)).

## Setting up a backward run

Because backward tracking starts at the end of the flow simulation and works toward its beginning, it can be done only in a separate simulation consuming the results of a completed flow model.

Backward tracking is enabled in TDIS with a new `BACKWARD` keyword option, which steps from the end of discretization to its beginning. The FMI package indexes the binary head and budget files at startup and reads records from the last time step to the first, keeping GWF's physical flow signs.

### TDIS and FMI setup

The completed GWF simulation must save all heads and flows required for post-processing:

- `SAVE_FLOWS` in the GWF name file.
- `SAVE_SPECIFIC_DISCHARGE` and `SAVE_SATURATION` in the GWF NPF package.
- `SAVE HEAD ALL` and `SAVE BUDGET ALL` in the GWF OC package.

For the PRT simulation, reuse the GWF model's TDIS file unchanged and add `BACKWARD` to the `OPTIONS` block:

```text
BEGIN OPTIONS
  BACKWARD
END OPTIONS

BEGIN DIMENSIONS
  NPER 2
END DIMENSIONS

BEGIN PERIODDATA
  100.0  1  1.0
  200.0 10  1.2
END PERIODDATA
```

Do not reorder stress periods or invert `TSMULT`. MODFLOW 6 reverses the periods and takes the reciprocal of each multiplier internally.

Configure the PRT FMI package to point to the GWF binary budget and head files (and optionally `GWFGRID`, which is recommended for grid validation and required when using `LOCAL_Z`), just as in a forward post-processing run.

### Restrictions and input checks

A simulation with `BACKWARD` in TDIS enforces these rules:

- **PRT models only**: any other model type in the simulation is an input error, including a GWF-PRT exchange.
- **No exchanges**: multiple independent PRT models may run backward in the same simulation, but exchanges (including PRT-PRT exchanges) are not permitted.
- **No adaptive time stepping (ATS)**: combining `BACKWARD` with ATS in TDIS is an input error, and flows from a GWF run that used ATS are not supported (rerun GWF with fixed time steps).
- **Strict TDIS and grid matching**: stress periods, step counts, and step lengths must match the GWF binary files, and the PRT grid must match the GWF grid, with two exceptions:
  - A stress period in the binary files that has only one time step may be divided into multiple time steps in PRT.
  - If the binary files contain only one time step in total and no nonzero storage flows, any stress periods may be used.

## Time, periods, and steps

As shown in [Conceptual framework](#conceptual-framework), all PRT input and output files use GWF simulation time `t` and GWF stress period and time step numbers. For example, if GWF has two stress periods of 100 and 200 days (total length `T = 300`), backward tracking starts at `t = 300` in period 2 and moves toward `t = 0` in period 1; a particle released at `t = 300` and tracked for 50 days is at `t = 250`.

Key timing rules:

- **`PERIOD` blocks**: in PRP and OC, `PERIOD` blocks apply in GWF's order, filling forward until the next block. A single `PERIOD 1` block covers all periods; periods before the first block have no settings. `PERIOD` blocks numbered above `NPER` are not loaded but still suppress the default release.
- **Step release keywords (`ALL`, `FIRST`, `LAST`, `STEPS`, `FREQUENCY`)**: refer to GWF's step numbers. A particle is released when tracking enters the chosen step, which is the end of that step in GWF. Thus `LAST` releases where tracking enters the period, and `FIRST` releases in the last step tracked in that period. With no release settings, a single particle releases at `t = T`.
- **Explicit times (`RELEASETIMES`, `TRACKTIMES`)**: specified as GWF simulation times `t`. When tracking backward, entries may be listed in either strictly increasing or strictly decreasing order. Release times greater than `T`, and negative release times unless `EXTEND_TRACKING` is enabled, are skipped with a warning.
- **`RELEASE_TIME_FREQUENCY`**: schedules releases at regular intervals counting back from `T`. For example, with `T = 250` and a frequency of `60`, particles release at `t = 250, 190, 130, 70, 10`.
- **Step-boundary coincidence**: if a step-based release setting coincides with an explicit or frequency-based release time on a step boundary (within `RELEASE_TIME_TOLERANCE`), one particle is released and reported under the step tracked first (the later GWF step).
- **Stopping and extending**: `STOPTIME` is a lower bound (tracking stops when `t` reaches it). `STOPTRAVELTIME` is a positive duration in either direction. `EXTEND_TRACKING` continues tracking before `t = 0` using the first GWF time step's flows (producing negative `t` and honoring negative release times), mirroring forward extension past `T` with the last step's flows; as in forward tracking, verify that the boundary period is steady state.
- **Output times**: input times written to output come back exactly as specified. Budget `totim` and `pertim`, the budget CSV, and the simulation list file `TIME SUMMARY` report the end of the GWF step (matching GWF's budget file), while a track record saved at a step end reports the particle's time (the start of the GWF step).

## Sources, sinks, and recharge

Reversing the flow field exchanges the roles of sources and sinks:

| Feature or flow term | Forward | Backward |
| --- | --- | --- |
| Inflow boundary (recharge, injection, inflow CHD) | Source | Sink (termination point) |
| Outflow boundary (pumping well, drain, outflow CHD) | Sink | Source (typical release area) |
| Release from storage | Source | Distributed sink (can terminate with status 5; does not trigger weak-source stop) |
| Boundary face termination (`IFLOWFACE`) | Where water leaves | Where water entered |
| Weak sink / source options | `STOP_AT_WEAK_SINK`, `TRACK_WEAKSINK` | `STOP_AT_WEAK_SOURCE` / `TRACK_WEAKSOURCE`, or `STOP_AT_WEAK_SINK` / `TRACK_WEAKSINK` |
| PRT particle mass budget | In at PRP points, out at terminations | Same tracking terms (in at arrival points, out at origins) |

Where a backward particle terminates in a cell with boundary inflow depends on how that inflow is assigned:

- **Assigned to a cell face (`IFLOWFACE`)**: a particle reaching that face terminates with status `2`.
- **Distributed over the cell with no other inflow faces** (strong source, or a cell whose only inflow was from storage): terminates with status `5`. No-exit-face termination is checked before the weak-source option.
- **Distributed over the cell with inflow from neighboring cells** (weak source): passes through by default. With `STOP_AT_WEAK_SOURCE` (or `STOP_AT_WEAK_SINK`), terminates with status `4`.

### Recharge and IFLOWFACE

Assign `IFLOWFACE -1` (the top face) to recharge packages (`RCH`, `UZF`) in the GWF simulation whenever you plan to track backward. Without `IFLOWFACE`, recharge is distributed over the cell volume:

- Vertical velocity fades to zero at the water table, so backward particles never reach the top face and continue traveling upgradient, producing tracks that are too long and ages that are too old.
- With `STOP_AT_WEAK_SOURCE` (or `STOP_AT_WEAK_SINK`), particles instead stop immediately upon entering the first recharge cell regardless of depth, producing ages that are too short.

In MODFLOW 6.9.0, a backward run logs a warning once per recharge package (`RCH`, `RCHA`, `UZF`) if any recharge inflow lacks a face assignment.

## Water table behavior

Within a saturated flow field, a backward path solution inverts an equivalent forward path to within the accuracy of the path solution except where the flow model's boundary conditions make this infeasible. Pathlines can only be traced backward where the map from equivalent forward pathlines' release points to termination points has two properties:

- no two paths converge on the same point at the same time (one-to-one)
- every point in the water lies on some forward path (onto)

These are the standard functional requirements of existence and uniqueness. Both can break at the water table, where a backward particle can meet the water table in two ways: reversed flow carries it upward out of the water, or the water table falls below it between time steps (where the water table rose during GWF).

When a Newton GWF model removes water from a dry-but-active cell above the water table (for example, evapotranspiration), that upward flow is preserved before reversal. Backward, it points downward, so a particle released at the water table travels down to where the water came from.

The diagrams below follow the same conventions as the MODFLOW 6.6.0 migration guide:

- Diamonds represent runtime conditions.
- Round-corner boxes and thick arrows represent user options (`DRY_TRACKING_METHOD`).
- Square boxes represent outcomes: green means the particle stays active, red means it terminates.

### Particle carried upward through the water table

If the top face of the cell is an assigned boundary face with inflow (`IFLOWFACE -1`), the particle terminates there with status `2`. Otherwise, PRT traces where the water entering from above came from:

- If the cell above is wet, the particle enters its bottom and continues tracking (reporting event `6`).
- If the cell above is dry-but-active (Newton), PRT follows the largest inflow upward through dry cells. If that inflow came from outside the model, the particle terminates with status `2` (reporting event `6`). If it came from a wet cell above or beside the dry column, forward paths entering the dry cell at different elevations can merge when they drop instantaneously to the same point on the water table, so the elevation before the drop cannot be recovered uniquely. `DRY_TRACKING_METHOD` controls what happens next:
  - `DROP` (default): moves the particle to the wet source cell and continues tracking (reporting event `6`). If the wet source cell is above, the particle enters its bottom; if beside, PRT places it on the nearest point of the shared face, halfway up the wet neighbor's saturated thickness (an arbitrary approximation).
  - `STOP`: terminates at the water table with status `7`.
  - `STAY`: enters the dry cell directly above the water table at its bottom (reporting event `6`) and remains stationary until an earlier time step when that cell is wet, or until stop time or simulation start.

```mermaid
flowchart LR
    TOPFACE{"Top face assigned boundary inflow?"} -->|Yes| TERM2A["Terminate (status 2)"]:::terminate
    TOPFACE -->|No| ABOVEWET{"Cell above wet?"}
    ABOVEWET -->|Yes| ENTERUP["Pass to bottom of cell above (event 6)"]:::active
    ABOVEWET -->|No, dry cell| SRC{"Largest inflow to dry cell(s)"}
    SRC -->|From cell above| SRC
    SRC -->|From outside model| TERM2B["Terminate (status 2, event 6)"]:::terminate
    SRC -->|From wet cell above or beside| DRY(DRY_TRACKING_METHOD)
    DRY ==>|DROP| PASSWET["Pass to wet source cell (event 6)"]:::active
    DRY ==>|STOP| TERM7["Terminate (status 7)"]:::terminate
    DRY ==>|STAY| STAY["Enter dry cell above, stay stationary (event 6)"]:::active

    classDef active stroke:#98fb98
    classDef terminate stroke:#f08080
```

### Water table falling below a particle between steps

Where the water table rose during GWF, stepping backward can leave a particle in the dry part of a cell or in a dry cell at the start of a newly tracked step. When the water table moves upward between time steps and recharge enters at the new top, no forward path can cross the newly saturated interval below the new water table in that same time interval, so a backward particle should not either. Because PRT cannot tell whether water at that elevation entered as recharge or rose with inflow from below or the side:

- If any external water entered through the water table of that cell column during the step just tracked, the particle terminates as recharge with status `2`.
- Otherwise, `DRY_TRACKING_METHOD` applies as in forward tracking (`DROP` drops the particle to the water table, `STOP` terminates with status `7`, and `STAY` holds it stationary).

```mermaid
flowchart LR
    RECH{"External inflow through water table in step just tracked?"} -->|Yes| TERM2["Terminate as recharge (status 2)"]:::terminate
    RECH -->|No| DRY(DRY_TRACKING_METHOD)
    DRY ==>|DROP| DROP["Drop to water table (event 6)"]:::active
    DRY ==>|STOP| TERM7["Terminate (status 7)"]:::terminate
    DRY ==>|STAY| STAY["Stay stationary"]:::active

    classDef active stroke:#98fb98
    classDef terminate stroke:#f08080
```

**Note**: Both outcomes are approximations because the water table changes abruptly between time steps. Where the water table rose mostly from lateral or upward inflow alongside a small amount of recharge in the same step, particles left behind terminate as recharge, which can shorten tracks and travel times. Shorter GWF time steps reduce this effect.

## Output control, status codes, and API

### Options and deprecations

- **`TRACK_WATERTABLE` replaces `TRACK_DROPPED` (PRT OC)**: `TRACK_DROPPED` is deprecated in MODFLOW 6.9.0 and accepted with a warning. Replace it with `TRACK_WATERTABLE`, which enables reporting for event code `6` in both forward tracking (drops to the water table) and backward tracking (exits through the water table).
- **`STOP_AT_WEAK_SOURCE` (PRT PRP) and `TRACK_WEAKSOURCE` (PRT OC)**: new backward-only options for weak-source termination and event reporting. Specifying either in a forward simulation is an input error. `STOP_AT_WEAK_SINK` and `TRACK_WEAKSINK` remain valid in both directions (applying to weak sources when tracking backward).

### Status and event codes

- **`ISTATUS = 4` (newly used in 6.9.0)**: particle terminated in a weak source cell when tracking backward (forward weak-sink termination remains `3`).
- **`ISTATUS = 10`**: particle terminated at stop time, or at the end (forward) or start (backward) of the simulation.
- **`IREASON = 4`**: particle entered a weak sink cell (forward) or weak source cell (backward).
- **`IREASON = 6`**: particle dropped to the water table (forward) or left the water through it (backward).

### Reading track files

Binary and CSV track file formats are unchanged and contain no direction column or header flag:

- Records are written in tracking order, with `t` decreasing along a backward track.
- A stable sort by `t` descending preserves tracking order, including simultaneous events such as a cell exit and termination.
- Direction can be inferred per particle from any record after release: `t < trelease` is backward; `t > trelease` is forward.

### BMI and API

The memory variable `TDIS/BACKWARD` indicates whether the simulation runs backward.

BMI time functions (`get_current_time`, `get_time_step`, `update_until`) and direct TDIS memory variables (`TOTIM`, `KPER`, `KSTP`) report PRT's internal clock rather than GWF simulation time:

- Time is elapsed backward time `tau = T - t`, counting up from `0` to `T` (where `T` is returned by `get_end_time`). Convert to GWF simulation time with `t = T - tau`.
- `KPER` and `KSTP` count in the order solved.
- Flows read through the API keep GWF's physical signs, matching the budget file.

## Migrating from MODPATH 7

See [Conceptual framework](#conceptual-framework) for how PRT's single time axis compares with MODPATH 7's reference-time scale (`T - t` matches MODPATH 7 tracking time when the reference time is `T`). Other differences:

| Topic | MODPATH 7 | PRT (MODFLOW 6.9.0) |
| --- | --- | --- |
| Endpoint ordering | `initial` is the release point | Track records start at the release point (`trelease`) |
| Weak sink and source options | Separate options; checks weak sources backward (status `4`) | `STOP_AT_WEAK_SOURCE` (backward-only) or `STOP_AT_WEAK_SINK` (either direction); status `4` backward, `3` forward |
| Status codes | `1` to `8` (`0` pending, `9` unknown) | Matches `1` to `8` (with `4` added in 6.9.0); `9` for subcell no exit or cycle, `10` for timeout |
| Moving water table | Scales particle elevation proportionally with saturated thickness | Keeps particle elevation; terminates as recharge or applies `DRY_TRACKING_METHOD` if left dry |
| Extended tracking | Only when the boundary time step is steady | Enabled with `EXTEND_TRACKING` (user verifies boundary period is steady) |
