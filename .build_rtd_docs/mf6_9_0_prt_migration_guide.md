# MODFLOW 6.9.0 Particle Tracking (PRT) Model Migration Guide

This document describes significant changes in behavior and capabilities introduced in MODFLOW 6.9.0, including backward particle tracking, new tie-breaking rules, and ternary method accuracy improvements.

This document is not a comprehensive list of changes. See the release notes for a complete list.

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Backward tracking](#backward-tracking)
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
- [Tie-breaking](#tie-breaking)
  - [Rules for tie-breaking time](#rules-for-tie-breaking-time)
  - [Rules for tie-breaking space](#rules-for-tie-breaking-space)
  - [Rules for tie-breaking events](#rules-for-tie-breaking-events)
  - [Events on boundaries](#events-on-boundaries)
    - [Exit steps](#exit-steps)
    - [End times](#end-times)
    - [Exit at once](#exit-at-once)
    - [Move along](#move-along)
    - [Fall in line](#fall-in-line)
    - [Sit in the corner](#sit-in-the-corner)
- [Accumulating events](#accumulating-events)
- [Ternary method accuracy](#ternary-method-accuracy)
  - [Small velocity gradients](#small-velocity-gradients)
  - [Flow parallel to a cell face](#flow-parallel-to-a-cell-face)
- [Things to look out for](#things-to-look-out-for)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Backward tracking

### Conceptual framework

Backward tracking starts particles at arrival points (such as a well screen, stream, or drain) and traces them against groundwater flow to find where the water entered the model and when it arrived.

PRT treats time differently than MODPATH 7.

MODPATH 7 uses two time scales. MODFLOW simulation time runs forward from `0` to the simulation's end time, while MODPATH tracking time proceeds, forward or backward, from a reference time where tracking time is considered to be `0`. Tracking time increases positively in both directions, so in backward tracking, MP7's time counts up as particles move toward the start of the flow simulation. Release times, stop time, time points, and output times are all in this inverse tracking time, measured from the reference time.

PRT uses a single time scale, the same as the GWF model, along with GWF's stress period and time step numbers. There is no reference time and no separate tracking-time axis. Forward tracking starts at `t = 0` and advances toward `T` (`t` increases). Backward tracking starts at `t = T` and steps back toward `0` (`t` decreases, and `kper` and `kstp` count down). Releasing particles partway through a backward run means specifying `trelease` directly as the GWF model's time. Travel time is thus `t - trelease` forward and `trelease - t` backward.

![Comparison of time concepts in MODPATH 7 and MODFLOW 6 PRT](_images/mf6_9_0_prt_time_concepts.svg)

Within a saturated flow field, a backward path inverts the corresponding forward path except where boundary conditions at the water table break invertibility (see [Water table behavior](#water-table-behavior)).

### Setting up a backward run

Because backward tracking starts at the end of the flow simulation and works toward its beginning, it can be done only in a separate simulation consuming the results of a completed flow model.

Backward tracking is enabled in TDIS with a new `BACKWARD` keyword option, which steps from the end of discretization to its beginning. The FMI package indexes the binary head and budget files at startup and reads records from the last time step to the first, keeping GWF's physical flow signs.

#### TDIS and FMI setup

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

#### Restrictions and input checks

A simulation with `BACKWARD` in TDIS enforces these rules:

- **PRT models only**: any other model type in the simulation is an input error, including a GWF-PRT exchange.
- **No exchanges**: multiple independent PRT models may run backward in the same simulation, but exchanges (including PRT-PRT exchanges) are not permitted.
- **No adaptive time stepping (ATS)**: combining `BACKWARD` with ATS in TDIS is an input error, and flows from a GWF run that used ATS are not supported (rerun GWF with fixed time steps).
- **Strict TDIS and grid matching**: stress periods, step counts, and step lengths must match the GWF binary files, and the PRT grid must match the GWF grid, with two exceptions:
  - A stress period in the binary files that has only one time step may be divided into multiple time steps in PRT.
  - If the binary files contain only one time step in total and no nonzero storage flows, any stress periods may be used.

### Time, periods, and steps

As shown in [Conceptual framework](#conceptual-framework), all PRT input and output files use GWF simulation time `t` and GWF stress period and time step numbers. For example, if GWF has two stress periods of 100 and 200 days (total length `T = 300`), backward tracking starts at `t = 300` in period 2 and moves toward `t = 0` in period 1; a particle released at `t = 300` and tracked for 50 days is at `t = 250`.

Key timing rules:

- **`PERIOD` blocks**: in PRP and OC, `PERIOD` blocks apply in GWF's order, filling forward until the next block. A single `PERIOD 1` block covers all periods; periods before the first block have no settings. `PERIOD` blocks numbered above `NPER` are not loaded but still suppress the default release.
- **Step release keywords (`ALL`, `FIRST`, `LAST`, `STEPS`, `FREQUENCY`)**: refer to GWF's step numbers. A particle is released when tracking enters the chosen step, which is the end of that step in GWF. Thus `LAST` releases where tracking enters the period, and `FIRST` releases in the last step tracked in that period. With no release settings, a single particle releases at `t = T`.
- **Explicit times (`RELEASETIMES`, `TRACKTIMES`)**: specified as GWF simulation times `t`. When tracking backward, entries may be listed in either strictly increasing or strictly decreasing order. Release times greater than `T`, and negative release times unless `EXTEND_TRACKING` is enabled, are skipped with a warning.
- **`RELEASE_TIME_FREQUENCY`**: schedules releases at regular intervals counting back from `T`. For example, with `T = 250` and a frequency of `60`, particles release at `t = 250, 190, 130, 70, 10`.
- **Step-boundary coincidence**: if a step-based release setting coincides with an explicit or frequency-based release time on a step boundary (within `RELEASE_TIME_TOLERANCE`), one particle is released and reported under the step tracked first (the later GWF step). See [Tie-breaking](#tie-breaking) for general boundary and event ordering rules.
- **Stopping and extending**: `STOPTIME` is a lower bound (tracking stops when `t` reaches it). `STOPTRAVELTIME` is a positive duration in either direction. `EXTEND_TRACKING` continues tracking before `t = 0` using the first GWF time step's flows (producing negative `t` and honoring negative release times), mirroring forward extension past `T` with the last step's flows; as in forward tracking, verify that the boundary period is steady state.
- **Output times**: input times written to output come back exactly as specified. Budget `totim` and `pertim`, the budget CSV, and the simulation list file `TIME SUMMARY` report the end of the GWF step (matching GWF's budget file), while a track record saved at a step end reports the particle's time (the start of the GWF step).

### Sources, sinks, and recharge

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

#### Recharge and IFLOWFACE

Assign `IFLOWFACE -1` (the top face) to recharge packages (`RCH`, `UZF`) in the GWF simulation whenever you plan to track backward. Without `IFLOWFACE`, recharge is distributed over the cell volume:

- Vertical velocity fades to zero at the water table, so backward particles never reach the top face and continue traveling upgradient, producing tracks that are too long and ages that are too old.
- With `STOP_AT_WEAK_SOURCE` (or `STOP_AT_WEAK_SINK`), particles instead stop immediately upon entering the first recharge cell regardless of depth, producing ages that are too short.

In MODFLOW 6.9.0, a backward run logs a warning once per recharge package (`RCH`, `RCHA`, `UZF`) if any recharge inflow lacks a face assignment.

### Water table behavior

Within a saturated flow field, a backward path solution inverts an equivalent forward path to within the accuracy of the path solution except where the flow model's boundary conditions make this infeasible. Pathlines can only be traced backward where the map from equivalent forward pathlines' release points to termination points has two properties:

- no two paths converge on the same point at the same time (one-to-one)
- every point in the water lies on some forward path (onto)

These are the standard functional requirements of existence and uniqueness. Both can break at the water table, where a backward particle can meet the water table in two ways: reversed flow carries it upward out of the water, or the water table falls below it between time steps (where the water table rose during GWF).

When a Newton GWF model removes water from a dry-but-active cell above the water table (for example, evapotranspiration), that upward flow is preserved before reversal. Backward, it points downward, so a particle released at the water table travels down to where the water came from.

The diagrams below follow the same conventions as the MODFLOW 6.6.0 migration guide:

- Diamonds represent runtime conditions.
- Round-corner boxes and thick arrows represent user options (`DRY_TRACKING_METHOD`).
- Square boxes represent outcomes: green means the particle stays active, red means it terminates.

#### Particle carried upward through the water table

If the top face of the cell is an assigned boundary face with inflow (`IFLOWFACE -1`), the particle terminates there with status `2`. Otherwise, PRT traces where the water entering from above came from:

- If the cell above is wet, the particle enters its bottom and continues tracking (reporting event `6`).
- If the cell above is dry-but-active (Newton), PRT follows the largest inflow upward through dry cells. If that inflow came from outside the model, the particle terminates with status `2` (reporting event `6`). If it came from a wet cell above or beside the dry column, forward paths entering the dry cell at different elevations can merge when they drop instantaneously to the same point on the water table, so the elevation before the drop cannot be recovered uniquely. `DRY_TRACKING_METHOD` controls what happens next:
  - `DROP` (default): moves the particle to the wet source cell and continues tracking (reporting event `6`). If the wet source cell is above, the particle enters its bottom; if beside, PRT places it on the nearest point of the shared face, halfway up the wet neighbor's saturated thickness (an arbitrary approximation).
  - `STOP`: terminates at the water table with status `7`.
  - `STAY`: enters the dry cell directly above the water table at its bottom and remains stationary until an earlier time step when that cell is wet, or until stop time or simulation start.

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
    DRY ==>|STAY| STAY["Enter dry cell above, stay stationary"]:::active

    classDef active stroke:#98fb98
    classDef terminate stroke:#f08080
```

#### Water table falling below a particle between steps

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

### Output control, status codes, and API

#### Options and deprecations

- **`TRACK_WATERTABLE` replaces `TRACK_DROPPED` (PRT OC)**: `TRACK_DROPPED` is deprecated in MODFLOW 6.9.0 and accepted with a warning. Replace it with `TRACK_WATERTABLE`, which enables reporting for event code `6` in both forward tracking (drops to the water table) and backward tracking (exits through the water table).
- **`STOP_AT_WEAK_SOURCE` (PRT PRP) and `TRACK_WEAKSOURCE` (PRT OC)**: new backward-only options for weak-source termination and event reporting. Specifying either in a forward simulation is an input error. `STOP_AT_WEAK_SINK` and `TRACK_WEAKSINK` remain valid in both directions (applying to weak sources when tracking backward).

#### Status and event codes

- **`ISTATUS = 4` (newly used in 6.9.0)**: particle terminated in a weak source cell when tracking backward (forward weak-sink termination remains `3`).
- **`ISTATUS = 10`**: particle terminated at stop time, or at the end (forward) or start (backward) of the simulation.
- **`IREASON = 4`**: particle entered a weak sink cell (forward) or weak source cell (backward).
- **`IREASON = 6`**: particle dropped to the water table (forward) or left the water through it (backward).

#### Reading track files

Binary and CSV track file formats are unchanged and contain no direction column or header flag:

- Records are written in tracking order, with `t` decreasing along a backward track.
- A stable sort by `t` descending preserves tracking order, including simultaneous events such as a cell exit and termination.
- Direction can be inferred per particle from any record after release: `t < trelease` is backward; `t > trelease` is forward.

#### BMI and API

The memory variable `TDIS/BACKWARD` indicates whether the simulation runs backward.

BMI time functions (`get_current_time`, `get_time_step`, `update_until`) and direct TDIS memory variables (`TOTIM`, `KPER`, `KSTP`) report PRT's internal clock rather than GWF simulation time:

- Time is elapsed backward time `tau = T - t`, counting up from `0` to `T` (where `T` is returned by `get_end_time`). Convert to GWF simulation time with `t = T - tau`.
- `KPER` and `KSTP` count in the order solved.
- Flows read through the API keep GWF's physical signs, matching the budget file.

### Migrating from MODPATH 7

See [Conceptual framework](#conceptual-framework) for how PRT's single time axis compares with MODPATH 7's reference-time scale (`T - t` matches MODPATH 7 tracking time when the reference time is `T`). Other differences:

| Topic | MODPATH 7 | PRT (MODFLOW 6.9.0) |
| --- | --- | --- |
| Endpoint ordering | `initial` is the release point | Track records start at the release point (`trelease`) |
| Weak sink and source options | Separate options; checks weak sources backward (status `4`) | `STOP_AT_WEAK_SOURCE` (backward-only) or `STOP_AT_WEAK_SINK` (either direction); status `4` backward, `3` forward |
| Status codes | `1` to `8` (`0` pending, `9` unknown) | Matches `1` to `8` (with `4` added in 6.9.0); `9` for subcell no exit or [cycle](#accumulating-events), `10` for timeout |
| Moving water table | Scales particle elevation proportionally with saturated thickness | Keeps particle elevation; terminates as recharge or applies `DRY_TRACKING_METHOD` if left dry |
| Extended tracking | Only when the boundary time step is steady | Enabled with `EXTEND_TRACKING` (user verifies boundary period is steady) |

## Tie-breaking

Some of PRT's particle state and output is discrete, e.g. the cell it's in, the current time step, the termination status. 

This raises questions from the particle's perspective, like:

1. When an event falls on a boundary in space or time, which side does it belong to? See [Events on boundaries](#events-on-boundaries).
2. When several events occur at the same time, in what order do they occur? See [Rules for tie-breaking events](#rules-for-tie-breaking-events).

Ties can't be avoided, and are often deliberate: e.g. symmetric flow, particles released on lines of symmetry or cell faces/corners, track times on time steps.

Wherever discrete choices like these must be made from numerical data, error can decide the answers, influenced by platform, compiler, flags, optimizations, etc. Without suitable handling, output may be irregular and/or the program may misbehave, e.g.:

- times decreasing
- times or locations (e.g. cells) duplicated or missed
- particles terminating for numerical (not physical) reasons
- simulations failing to finish within a reasonable runtime
- different results on different platforms or compilers

PRT now tries to make ties less likely under typical modeling conditions by moving thresholds away from boundaries, with a relative tolerance for certain floating point comparisons.

PRT also introduces some new tie-breaking rules. Tie-breaking is guided by the general principle that user-specified boundaries take precedence over computed values. Where this principle is insufficient, ties are broken according to a fixed set of rules.

This has the consequence that exact ties will now produce the same discrete output on all platforms. Times and positions may still vary by roundoff. Near-ties are not guaranteed to produce the same output. Particles near corners, flow divides or stagnation points may not behave identically on all platforms and compilers. Pathline positions and times should be compared with a tolerance suited to the flow solution.

### Rules for tie-breaking time

In this section, "tracking time" refers to a requested `TRACKTIMES` output time (not MODPATH 7's elapsed tracking-time axis described [above](#conceptual-framework)).

Where a computed time is within a relative tolerance of a given time, such as a time step end or a tracking time, the computed time moves to the given time.

This may move the particle's clock very slightly. Its position is still computed from the unmoved time.

Once times are equal, simultaneous events are reported in a fixed [order](#rules-for-tie-breaking-events).

### Rules for tie-breaking space

Where numerical error could decide a particle's discrete position, e.g. exit face, containing (sub)cell, or whether it is above/below the water table, the computed value snaps to the user- or model-specified geometry:

- A particle within tolerance of the face it exits through exits in exactly zero time. Travel times are never negative.
- A particle within tolerance of the cell's saturated top is considered wet, not dry, and tracked normally.

Choosing among several exit faces is not a snap, but a fixed order. Rectilinear exit solutions within tolerance of one another are tie-broken as such: x, then y, then z, in the cell's local frame. With the ternary method: lateral faces before vertical, and among a subcell's lateral faces, the cell face before the internal edges. So a particle reaching a cell corner leaves through the cell face of the subcell it is in.

A particle on the line from a cell's center to a vertex, between two ternary subcells, goes in the one on the left, looking from the center toward the vertex. A particle at the center goes in the subcell the velocity there points into.

### Rules for tie-breaking events

Simultaneous events of different types occur in the following order:

1. release
2. tracking time
3. entering a weak sink (forward) or weak source (backward) cell, crossing the water table (dropping to or exiting through it), or exiting a cell
4. time step
5. termination

A particle can pass through several cells at the same time, so events in the third group can repeat, in the order the particle visits the cells.

This follows the general principle that events on a boundary belong to the lower side, i.e. should be reported as soon as possible.

For example,

- a tracking time coincident with the release is reported at the release point, before the particle drops, moves or terminates;
- a tracking time coincident with a cell exit is reported in the cell being left, before the exit record;
- a cell exit coincident with a time step occurs before the time step, recording its time step column as the previous value.

Releases scheduled by period block at the start of a time step are an exception.

### Events on boundaries

A number of specific cases have been addressed. Perhaps you've seen one or more of these, but we hope not!

#### Exit steps

An exit near the end of a time step was reported in whichever step roundoff put it in. An exit just after the step end came after a time step record in the cell being left.

Now an exit within the tolerance of the step end, on either side, moves onto it. The exit belongs to the earlier step, whose flow brought the particle to the face. The time step record follows the exit, in the new cell.

Moving exits from both sides puts every platform at exactly the step end, so the next subcell starts from the same place and time. A particle that enters a subcell exactly at the step end leaves it in that step only if its exit time is exactly the step end.

#### End times

The simulation end is a sum of period lengths, and a stop time from `STOPTRAVELTIME` is release time plus travel time. Either can fall just short of the value expected. Ten periods of 0.1 end at 0.9999999999999999, and 0.7 + 0.1 is 0.7999999999999999. A tracking time of 1.0 or 0.8, or a release time of 1.0, then fell after the end and was missed. This happens on every platform, and is common with fractional period lengths.

Now the simulation end moves onto a tracking or release time within the tolerance after it. A stop time from `STOPTRAVELTIME` moves onto a tracking time within the tolerance after it, but not past `STOPTIME`. A stop time from `STOPTIME` does not move.

Without `EXTEND_TRACKING`, a warning gives the number of tracking times after the simulation end (or before `t = 0` when tracking backward).

#### Exit at once

A particle on the face it exits through, such as one released there, should exit at once. Its travel time is the log of a ratio of velocities, which is exactly 1 on the face. Some compilers replace the division with multiplication by a reciprocal, which can give a ratio just under 1 and a travel time of about 1e-16, negative or positive. A negative travel time made times decrease, and moved tracking times into the wrong cell or lost them.

Now such a particle exits in exactly zero time, and travel times are never negative. Affected builds include Intel ifx with default options and gfortran with `-ffast-math`. Other builds are unchanged.

#### Move along

A ternary particle moving exactly along an internal edge between subcells, for instance on a line of symmetry, can only reach another face at a corner. There, roundoff could make every face reject the exit, and the particle was terminated with status 9.

Now, when no face finds an exit, the particle exits at the corner it is moving toward. A particle approaching a stagnation point still ends with status 9.

#### Fall in line

Lines from a cell's center to its vertices are the internal edges between subcells. A particle released on one, or within roundoff of it, could fall just outside both neighboring subcells, and the simulation stopped with "initial triangle not found". Now the particle goes in one of the two, by a fixed [rule](#rules-for-tie-breaking-space).

#### Sit in the corner

A particle reaching a cell corner reaches two or three faces at once. Each face's exit time is computed from its own velocities, so they differed by roundoff, and the difference picked which neighbor the particle visited, for little or no time, on the way to the diagonal cell. With the ternary method, roundoff could also put the crossing just past the end of the cell face, ruling that face out.

Now exit times within roundoff of each other are tied, and the tie goes by a fixed [order](#rules-for-tie-breaking-space): x, then y, then z, or with the ternary method, the cell face of the subcell the particle is in. A ternary crossing within roundoff of the corner is moved onto it. The particle still visits a neighbor on the way.

One case remains. Positions are rounded to model coordinates between cells. With large coordinates, a particle following the line from a ternary cell's center to a corner can land on either side of it in the next cell, so roundoff can still pick the neighbor there.

## Accumulating events

A particle can go around a closed loop of cells or subcells without reaching the end of its time step:

- In zero time, when roundoff makes two ternary subcells each send a particle on their shared edge back to the other. With the [precision fix](#small-velocity-gradients), no such case is known.
- Around a closed loop in the flow field. Flow with XT3D or ghost nodes can circulate around a vertex, against the head gradient, which is numerical. Variable-density flow can have physical convection cells.

Before, such a particle could hang the simulation. Now a particle that leaves the same cell or subcell through the same face often enough to go around more than 1000 times before the step ends is terminated with status 9 and a warning. The warning gives the release point, cell, time per loop and time of termination. A particle on a slower loop continues.

Detection is on by default. It checks the particle's last 50 exits, so a loop with more exits is missed. On a coarse grid a particle in a convection cell may be terminated, while on a fine grid it continues.

Status 9 does not tell physical loops from numerical ones. Where flow should not circulate, a loop points to a numerical problem. To track around physical loops, use shorter time steps. To limit tracking time, use `STOPTRAVELTIME`.

## Ternary method accuracy

### Small velocity gradients

<!-- Pending #3286. Remove this section if it is not merged for 6.9.0. -->

The ternary method computes position in a subcell with an exponential formula, or a linear one if the velocity gradient is below 1e-10. Just above that, the exponential formula subtracts two large, nearly equal numbers and loses about 6 digits. Such gradients are common in nearly uniform flow. Exits could then be missed, giving status 9 or [loops](#accumulating-events).

Now one formula is used for every gradient, with no loss of precision.

![Ternary position error versus relative velocity gradient](_images/prt-ternary-cliff.png)

The new formula keeps gradient terms the linear one dropped, so results in nearly uniform flow change slightly. Elsewhere they change only by roundoff.

### Flow parallel to a cell face

Misplaced parentheses in the exit time for flow parallel to a subcell's cell face, speeding up or slowing down along it, gave wrong travel times or stopped the simulation with "texit is negative". This is fixed.

A division by zero in uniform flow could also stop debug builds.

## Things to look out for

Most existing forward models will need no changes to input files and will see no significant change to output files. In a number of cases, an MF6.9.0 PRT model may behave differently than prior versions or need small updates:

- `TRACK_DROPPED` is deprecated in favor of `TRACK_WATERTABLE` (accepted with a warning in 6.9.0).
- When tracking backward, assign `IFLOWFACE -1` to recharge packages (`RCH`, `UZF`) in the GWF simulation so particles terminate at the water table instead of continuing upgradient or stopping early.
- A particle passing exactly over a corner may transit a neighboring cell in zero time (with Pollock's method) or tiny but nonzero time (with the ternary method).
- 6.9.0 will issue a warning if you've configured tracking times after the simulation's end (or before `t = 0` when tracking backward), where previously these would be silently skipped. You may want to enable `EXTEND_TRACKING` to include these tracking times, or remove them.
- Since cycle detection is now more sensitive, some particles that previously reached a boundary may now terminate with status 9 and a cycle warning. In this case, first confirm that circulating flow is a physically plausible flow model result. If so, using shorter time steps may allow tracking to proceed.
- Particles released at or very slightly above the simulated water table are now tracked normally, i.e. the tracking method determines if a particle is wet or dry with a small tolerance. If a particle is meant to be dry upon release, position it a non-negligible distance above the water table.
