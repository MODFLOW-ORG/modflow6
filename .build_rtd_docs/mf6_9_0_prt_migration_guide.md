# MODFLOW 6.9.0 Particle Tracking (PRT) Model Migration Guide

This document describes significant changes in behavior and capabilities introduced in MODFLOW 6.9.0, including backward particle tracking, new tie-breaking rules, cycle detection by default, and ternary method accuracy improvements.

This document is not a comprehensive list of changes. See the release notes for a complete list.

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Things to look out for](#things-to-look-out-for)
- [Backward tracking](#backward-tracking)
  - [Arrow of time](#arrow-of-time)
  - [Requirements and restrictions](#requirements-and-restrictions)
  - [Sources, sinks, and recharge](#sources-sinks-and-recharge)
  - [Water table behavior](#water-table-behavior)
    - [Meeting the water table from above](#meeting-the-water-table-from-above)
    - [Meeting the water table from below](#meeting-the-water-table-from-below)
  - [Controlling and interpreting output](#controlling-and-interpreting-output)
    - [Options and deprecations](#options-and-deprecations)
    - [Status and event codes](#status-and-event-codes)
    - [Interpreting track files](#interpreting-track-files)
    - [BMI and API](#bmi-and-api)
  - [Comparison to MODPATH 7](#comparison-to-modpath-7)
- [Tie-breaking](#tie-breaking)
  - [Rules for tie-breaking time](#rules-for-tie-breaking-time)
  - [Rules for tie-breaking space](#rules-for-tie-breaking-space)
  - [Rules for tie-breaking events](#rules-for-tie-breaking-events)
  - [Events on boundaries](#events-on-boundaries)
    - [Exit steps](#exit-steps)
    - [End times](#end-times)
    - [Particles starting on an exit face](#particles-starting-on-an-exit-face)
    - [Particles moving along subcell edges](#particles-moving-along-subcell-edges)
    - [Particles released on subcell edges](#particles-released-on-subcell-edges)
    - [Exits at cell corners](#exits-at-cell-corners)
- [Cyclic pathlines](#cyclic-pathlines)
- [Ternary method accuracy](#ternary-method-accuracy)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Things to look out for

Most existing forward models will need no changes to input files and will see no significant change to output files. Some models may behave differently or need small updates:

- `TRACK_DROPPED` is deprecated in favor of `TRACK_WATERTABLE` (accepted with a warning in 6.9.0). Event code `6` is unchanged, but now means "crossed the water table" rather than "dropped to the water table". See [Options and deprecations](#options-and-deprecations).
- Ties, such as a particle passing exactly over a cell corner or a cell exit coinciding with the end of a time step, are now broken by fixed rules. The order of simultaneous events, or the cell or time step they are reported in, may change. See [Tie-breaking](#tie-breaking).
- Particles released at or very slightly above the simulated water table are now tracked normally, because the tracking method now uses a small tolerance to determine whether a particle is wet or dry. If a particle is meant to be dry upon release, position it a non-negligible distance above the water table. See [Rules for tie-breaking space](#rules-for-tie-breaking-space).
- Particles above the water table in a partially saturated cell that no water leaves through any face now follow `DRY_TRACKING_METHOD`. Previously they terminated immediately with status `5`. They still do if a sink captures all the water entering the cell. See [Meeting the water table from above](#meeting-the-water-table-from-above).
- MODFLOW 6.9.0 issues a warning if you have configured tracking times after the simulation's end (or before `t = 0` when tracking backward), where previously these were silently skipped. You may want to enable `EXTEND_TRACKING` to include these tracking times, or remove them. See [End times](#end-times).
- Since cycle detection is now enabled by default, some particles that previously reached a boundary may now terminate with status 9 and a cycle warning. In this case, first confirm that circulating flow is a physically plausible flow model result. If so, using shorter time steps may avoid termination and allow tracking to proceed. See [Cyclic pathlines](#cyclic-pathlines).
- With the ternary method, results in nearly uniform flow may change slightly. See [Ternary method accuracy](#ternary-method-accuracy).

## Backward tracking

In backward tracking, particle release points represent destinations rather than sources. Particles are tracked in reverse, against the groundwater flow. Backward tracking can be used to find the source and travel time of water or solute.

Within a saturated flow field, a backward path inverts the corresponding forward path except where boundary conditions at the water table break invertibility (see [Water table behavior](#water-table-behavior)).

### Arrow of time

While PRT generally aims to follow precedent established by MODPATH 7, time is treated differently. MODPATH 7 input and output files use an independent time axis while PRT shares the GWF model's time axis.

In a flow model, time runs forward from 0 to the simulation's end time. MODPATH defines its own 0, called the "reference time", which may occur at any point in the flow simulation. Particle tracking time increases from the reference time whether particles are tracked forward or backward. Backward tracking time thus increases as particles approach the flow model's start time. Particle release times, particle stop times, and tracking times are all defined as an absolute duration from the reference time, positive for either direction of tracking.

PRT input and output uses a single time scale, the same as the GWF model, along with GWF's stress period and time step numbers. There is no separate reference time or time axis. Forward tracking starts at 0 and advances forward. Backward tracking starts at the flow model's end and steps back toward 0, with `KPER` and `KSTP` counting down. Particle release times are specified in flow model time, i.e. a release time refers to the same instant whether tracking forward or backward.

![Comparison of time concepts in MODPATH 7 and MODFLOW 6 PRT](_images/mf6_9_0_prt_time_concepts.svg)

Some particular cases deserve further clarification:

- Budget `totim` and `pertim`, the budget CSV, and the model list file `TIME SUMMARY` report the end of the GWF step, matching GWF's budget file. In backward mode this is the time at which tracking of the step begins.
- A time step event in backward mode occurs at the start of the GWF step. In forward mode it occurs at the end.
- Stress period release configuration keywords (`ALL`, `FIRST`, `LAST`, `STEPS`, `FREQUENCY`) use GWF's step numbering. A particle is released when tracking begins the chosen step, which is the end of that step from the flow model's perspective. Thus in backward mode `LAST` releases in the period's first tracked step, and `FIRST` releases in its last.
- With no release settings, a single release occurs at the end of the simulation, mirroring the default behavior in forward mode (a single release at the beginning).
- Explicit release or tracking times (`RELEASETIMES`, `TRACKTIMES`) may be listed in either strictly increasing or strictly decreasing order when tracking backward. When tracking backward, release times after the simulation's end are always skipped with a warning; negative release times are skipped with a warning unless `EXTEND_TRACKING` is enabled.
- `EXTEND_TRACKING` continues tracking before the start of the simulation in backward mode, using the first GWF time step's flows, reporting negative time and honoring negative release times. This mirrors forward extension past the end of the simulation with the last step's flows. In both cases the extended period must be steady state. MODFLOW 6 reuses that step's flows and does not check this.
- `STOPTIME` is an upper bound in forward mode and a lower bound in backward mode.
- There are two major exceptions to PRT's policy of respecting the flow model's time axis:
  - `STOPTRAVELTIME` is a positive duration in either direction of tracking. Travel time is the time elapsed since the particle's release: current time minus release time in forward mode, release time minus current time in backward mode.
  - `RELEASE_TIME_FREQUENCY` schedules releases at regular intervals counting forwards from the start of the simulation in forward mode, and backwards from the end in backward mode.


Finally, note that MODFLOW 6 simulation time always advances from zero internally. Users of the BMI need not invert the time step logic driving particle tracking simulations, but must manually invert the time read off internal variables (see [BMI and API](#bmi-and-api)) to obtain the GWF time axis view reported in input and output files.

### Requirements and restrictions

Because backward tracking starts at the end of the flow simulation and works toward its beginning, it can be done only in a separate simulation with a flow model interface (FMI) package.

The GWF simulation must save all heads and flows:

- `SAVE_FLOWS` in the GWF name file.
- `SAVE_SPECIFIC_DISCHARGE` and `SAVE_SATURATION` in the GWF NPF package.
- `SAVE HEAD ALL` and `SAVE BUDGET ALL` in the GWF OC package.

Backward tracking is enabled in TDIS with a new `BACKWARD` keyword option, which configures the simulation to step from the end of the time discretization to its beginning. The PRT simulation may simply reuse the GWF model's TDIS file, unchanged besides adding `BACKWARD` to the `OPTIONS` block:

```text
BEGIN OPTIONS
  BACKWARD
END OPTIONS
```

Do not reorder stress periods or invert `TSMULT`. MODFLOW 6 reverses the periods and takes the reciprocal of each multiplier internally.

The FMI package needs no change for backward runs.

A number of restrictions are enforced for backward tracking simulations:

- PRT models only.
- No exchanges.
- No adaptive time stepping (ATS), in either the GWF or PRT simulation.
- The PRT grid must match the GWF grid.
- TDIS stress periods, step counts, and step lengths must match the flow model's binary output files, with two exceptions:
  - A stress period with one time step in the flow model may be divided into multiple time steps in PRT.
  - If the flow model is steady state (has only one time step in total and no nonzero storage flows), any TDIS may be configured for PRT.

### Sources, sinks, and recharge

Reversing the flow field switches the roles of sources and sinks. Below, "inflow", "outflow", "source" and "sink" describe the flow model. A backward particle sees inflow as outflow, and a source as a sink.

How a backward particle terminates in a cell with inflow from a boundary or storage depends on how that inflow is routed:

- Boundary inflow through an assigned boundary face: particles reaching the face terminate with status `2`, as at an assigned outflow face in forward simulations.
- Boundary inflow with no assigned face: the inflow is treated as a distributed source. If the cell has no inflow from neighboring cells (a strong source), particles terminate with status `5`. If it has some (a weak source), particles pass through by default, or terminate with status `4` if the PRP package has `STOP_AT_WEAK_SOURCE` or `STOP_AT_WEAK_SINK`.
- Release from storage: also treated as a distributed source, and does not trigger `STOP_AT_WEAK_SOURCE` or `STOP_AT_WEAK_SINK`. Particles can still terminate with status `5` if the cell's only inflow is from storage.

We recommend assigning `IFLOWFACE -1` (the top face) to `RCH`, `RCHA`, and `UZF` packages in the flow model when tracking backward, so particles terminate at the water table. Without `IFLOWFACE`, recharge is distributed over the cell volume, which causes two problems:

- Vertical velocity fades to zero at the water table, so backward particles may fail to reach the top face and continue traveling upgradient, producing unrealistically long paths.
- With `STOP_AT_WEAK_SOURCE` (or `STOP_AT_WEAK_SINK`), particles instead stop immediately upon entering the first recharge cell regardless of depth, producing paths that are too short.

Backward simulations warn if any recharge packages (`RCH`, `RCHA`, `UZF`) lack boundary face assignments.

### Water table behavior

Backward paths invert forward paths only where the mapping between release and termination points is unique and complete: no two forward paths merge, and every point lies on some forward path. Both conditions can break at the water table. Forward paths can merge when particles at different elevations drop through dry space to the same point on the water table. Newly saturated elevations can lack a forward path from the previous step when the water table rises between time steps, so a backward particle arriving there has no path to follow into that step.

A particle can meet the water table from above or from below. The sections below describe how PRT behaves in every case.

In many cases the outcome is controlled by `DRY_TRACKING_METHOD`. Where it applies, the same options are supported in forward and backward tracking:

- `DROP` (default): assumes water drops instantaneously through dry space to the water table. The particle follows the water. With `DROP`, a particle can cross the water table from above in either direction, and from below only in backward mode.
- `STOP`: terminates the particle.
- `STAY`: holds the particle stationary until a later (forward) or earlier (backward) time step when that elevation is wet, or until stop time or the end (forward) or start (backward) of the simulation.

Flowchart legend:

```mermaid
%%{init: {"themeVariables": {"fontSize": "11px"}, "flowchart": {"nodeSpacing": 16, "rankSpacing": 22, "padding": 4, "useMaxWidth": false}}}%%
flowchart LR
    LC{"Runtime condition"} -->|state| LA["Active"]:::active
    LO(User option) ==>|option| LT["Terminates"]:::terminate

    classDef active stroke:#98fb98
    classDef terminate stroke:#f08080
```

#### Meeting the water table from above

Particles meeting the water table from above are handled as follows:

```mermaid
flowchart LR
    RECH{"Backward, water table fell below particle, and external inflow through water table in step just tracked?"} -->|Yes| TERM2["Terminate (status 2)"]:::terminate
    RECH -->|No| CAPT{"Partially saturated cell where a sink (forward) or source (backward) accounts for all flow?"}
    CAPT -->|Yes| TERM5A["Terminate (status 5)"]:::terminate
    CAPT -->|No| DRY(DRY_TRACKING_METHOD)
    DRY ==>|DROP| WETBELOW{"Water below?"}
    WETBELOW -->|Yes| DROP["Drop to water table"]:::active
    WETBELOW -->|No| TERM5["Terminate (status 5)"]:::terminate
    DRY ==>|STOP| TERM7["Terminate (status 7)"]:::terminate
    DRY ==>|STAY| STAY["Stay stationary"]:::active

    classDef active stroke:#98fb98
    classDef terminate stroke:#f08080
```

The first check is explained under "Water table falling below a particle between steps", below.

**Particle released above the water table (forward and backward)**

A particle released in a dry-but-active Newton cell or in the dry upper portion of a partially saturated cell follows `DRY_TRACKING_METHOD` in both forward and backward tracking. The exception is a partially saturated cell where a sink (forward) or source (backward) accounts for all the flow through the cell. There the particle terminates immediately with status `5`. (In non-Newton models, completely dry cells are inactive, so release is governed by `DRAPE` or terminates unreleased with status `8`.) In backward tracking, when a Newton flow model removes water from a dry-but-active cell above the water table (for example, evapotranspiration), that upward flow across the water table reverses into downward flow, so a particle that drops to the water table is carried down into the saturated zone.

![Particle released above the water table in forward and backward tracking](_images/mf6_9_0_prt_watertable_release.svg)

**Particle carried from a wet cell into a dry cell (forward only)**

In forward tracking, gravity carries water downward from a wet cell above or beside a dry-but-active Newton cell to the water table below, and `DRY_TRACKING_METHOD` controls the outcome. When the wet cell is beside the dry column, lateral entry scales the particle's elevation by the destination cell's saturation (zero), placing it at the bottom of the dry cell before `DRY_TRACKING_METHOD` applies; under `DROP`, particles leaving the wet neighbor at different elevations merge onto the same point on the water table.

This case does not occur in backward tracking, where reversed flow instead carries particles upward from below the water table (see [Meeting the water table from below](#meeting-the-water-table-from-below)).

![Forward particle carried from a wet cell into a dry Newton cell](_images/mf6_9_0_prt_watertable_wet_to_dry_fwd.svg)

**Water table falling below a particle between steps (forward and backward)**

When the water table falls in the direction of tracking and leaves a particle in dry space at the start of the next time step:

- In forward tracking, `DRY_TRACKING_METHOD` applies directly without checking for external inflow.
- In backward tracking (where the water table rose during GWF), stepping backward can leave a particle in the dry part of a cell or in a dry cell at the start of the newly tracked step. The outcome depends on whether external water entered through the water table during the step just tracked:
  - If external water entered through an assigned top boundary face of the water-table cell in that column, or (beneath dry Newton cells) if the largest inflow traced upward through the dry column came from outside the model, the particle terminates as recharge with status `2`.
  - Otherwise, `DRY_TRACKING_METHOD` applies as in forward tracking.

The backward rule checks for external inflow because the particle's elevation was dry in the earlier GWF step, so no forward path from that step reached it. When recharge also entered at the higher water table, PRT cannot tell whether water at that elevation entered as recharge or arrived from lateral or upward inflow.

![Water table falling below a particle between time steps in forward and backward tracking](_images/mf6_9_0_prt_watertable_falling.svg)

**Note**: Both backward outcomes are approximations because the water table changes abruptly between time steps. Where the water table rose mostly from lateral or upward inflow alongside a small amount of recharge in the same step, particles left behind terminate as recharge, which can shorten tracks and travel times. Shorter GWF time steps reduce this effect.

#### Meeting the water table from below

**Particle carried upward through the water table (forward and backward)**

Forward:

In forward tracking, any upward flow out of the water table into a dry cell with a sink above or through an assigned top boundary face is extraction by a sink or boundary, so the particle terminates at the water table with status `2`. Upward flow through the water table without an assigned top boundary face or a sink in dry cells directly above is treated as solver error and set to zero.

![Forward particle carried upward through the water table](_images/mf6_9_0_prt_watertable_upward_fwd.svg)

Backward:

In backward tracking, if the top face of the cell is an assigned boundary face with inflow, the particle terminates there with status `2`. Otherwise, PRT traces where the water entering from above came from.

![Backward particle carried upward through the water table beneath a dry Newton cell](_images/mf6_9_0_prt_watertable_upward.svg)

- If the cell above is wet, the particle enters its bottom and continues tracking.
- If the cell above is dry-but-active (Newton), PRT follows the largest inflow upward through dry cells. If that inflow came from outside the model, the particle terminates at the water table. If it came from a wet cell above or beside the dry column, `DRY_TRACKING_METHOD` controls whether and how the particle crosses the dry column:
  - `DROP` (default): moves the particle to the wet source cell and continues tracking. If the wet source cell is directly above, the particle enters its bottom. If the wet source cell is beside the dry column, forward paths leaving that neighbor at different elevations merge when they drop to the same point on the water table, so the original elevation cannot be recovered uniquely; PRT places the particle on the nearest point of the shared face, halfway up the wet neighbor's saturated thickness.
  - `STOP`: terminates at the water table.
  - `STAY`: enters the dry cell directly above the water table at its bottom and remains stationary until an earlier time step when that cell is wet, or until stop time or the start of the simulation.

```mermaid
flowchart LR
    TOPFACE{"Top face assigned boundary inflow?"} -->|Yes| TERM2A["Terminate (status 2)"]:::terminate
    TOPFACE -->|No| ABOVEWET{"Cell above wet?"}
    ABOVEWET -->|Yes| ENTERUP["Pass to bottom of cell above"]:::active
    ABOVEWET -->|No, dry cell| SRC{"Largest inflow to dry cell(s)"}
    SRC -->|From dry cell above| SRC
    SRC -->|From outside model| TERM2B["Terminate (status 2)"]:::terminate
    SRC -->|From wet cell above or beside| DRY(DRY_TRACKING_METHOD)
    DRY ==>|DROP| PASSWET["Pass to wet source cell"]:::active
    DRY ==>|STOP| TERM7["Terminate (status 7)"]:::terminate
    DRY ==>|STAY| STAY["Enter dry cell above, stay stationary"]:::active

    classDef active stroke:#98fb98
    classDef terminate stroke:#f08080
```

**Water table rising above a particle between steps (forward and backward)**

A particle held stationary by `STAY` in dry space is submerged if the water table rises above its elevation in the next tracked step (rising in GWF time for forward tracking, or falling in GWF time for backward tracking). It is now wet and resumes tracking normally.

![Water table rising above a particle between time steps in forward and backward tracking](_images/mf6_9_0_prt_watertable_rising.svg)

### Controlling and interpreting output

#### Options and deprecations

- **`TRACK_WATERTABLE` replaces `TRACK_DROPPED` (PRT OC)**: `TRACK_DROPPED` is deprecated in MODFLOW 6.9.0 and accepted with a warning. Replace it with `TRACK_WATERTABLE`, which enables reporting for event code `6` in both forward tracking (drops to the water table) and backward tracking (exits through the water table).
- **`STOP_AT_WEAK_SOURCE` (PRT PRP) and `TRACK_WEAKSOURCE` (PRT OC)**: new backward-only options for weak-source termination and event reporting. Specifying either in a forward simulation is an input error. `STOP_AT_WEAK_SINK` and `TRACK_WEAKSINK` remain valid in both directions (applying to weak sources when tracking backward).

#### Status and event codes

- **`ISTATUS = 4` (newly used in 6.9.0)**: particle terminated in a weak source cell when tracking backward (forward weak-sink termination remains `3`).
- **`ISTATUS = 10`**: particle terminated at stop time, or at the end (forward) or start (backward) of the simulation (particles held by `STAY` in a completely dry cell terminate with status `5` at the simulation boundary).
- **`IREASON = 4`**: particle entered a weak sink cell (forward) or weak source cell (backward).
- **`IREASON = 6`**: particle crossed the water table, either dropping to it inside a partially saturated cell, or (backward only) leaving the water through it. Previously described as "dropped to the water table".

#### Interpreting track files

Binary and CSV track files do not directly indicate whether tracking is forward or backward, but tracking order and direction can be read from the records:

- Records are written in tracking order, with `t` decreasing along a backward track.
- To sort records, use `t` descending for backward tracks and ascending for forward tracks. A stable sort preserves tracking order, including simultaneous events such as a cell exit and termination.
- Direction can be inferred per particle from any record with `t` different from `trelease`: `t < trelease` is backward; `t > trelease` is forward.

#### BMI and API

The memory variable `TDIS/BACKWARD` indicates whether the simulation runs backward.

BMI time functions (`get_current_time`, `get_time_step`, `update_until`) and direct TDIS memory variables (`TOTIM`, `KPER`, `KSTP`) report PRT's internal clock rather than GWF simulation time. The internal clock and period/step counters always increase: internal time `tau = T - t` counts up from `0` to `T` (where `T` is returned by `get_end_time`), giving GWF simulation time `t = T - tau`.

Flows read through the API keep GWF's physical signs, matching the budget file, and are inverted as necessary by the tracking method.

### Comparison to MODPATH 7

A few points of comparison are worth mentioning:

- PRT follows MODPATH 7's particle status code convention, distinguishing "stopped at weak sink" (status 3) from "stopped at weak source" (status 4).
- MODPATH 7 has separate options for weak sinks and sources. In PRT, one option can serve both (see [Options and deprecations](#options-and-deprecations)).
- MODPATH 7 scales particle elevation proportionally with saturated thickness. PRT keeps particle elevation fixed across time steps and determines whether particles above the water table terminate or remain active based on recharge and `DRY_TRACKING_METHOD`.

## Tie-breaking

Part of a particle's state and output is discrete, such as the cell it occupies, the current time step, and its termination status.

This raises two questions:

1. When an event falls on a boundary in space or time, which side does it belong to? See [Events on boundaries](#events-on-boundaries).
2. When several events occur at the same time, in what order do they occur? See [Rules for tie-breaking events](#rules-for-tie-breaking-events).

Ties cannot be avoided and are often deliberate, such as symmetric flow, particles released on lines of symmetry or cell faces and corners, or tracking times that coincide with time step boundaries.

Wherever discrete choices like these must be made from numerical data, floating-point error can decide the outcome, depending on platform, compiler, flags, and optimizations. Without suitable handling, output may be irregular or the program may misbehave:

- Output times can become non-monotonic (negative travel times).
- Times or locations (such as cells) can be duplicated or missed.
- Particles can terminate for numerical rather than physical reasons.
- Simulations can fail to finish within a reasonable runtime.
- Results can differ across platforms or compilers.

PRT now treats values within a relative tolerance of a boundary as exactly on it, so roundoff is less likely to decide the outcome.

PRT also introduces new tie-breaking rules, guided by the general principle that user-specified boundaries take precedence over computed values. Where this principle is insufficient, ties are broken according to a fixed set of rules.

As a result, exact ties now produce the same discrete output on all platforms. Times and positions may still vary by roundoff. Near-ties are not guaranteed to produce the same output. Particles near corners, flow divides, or stagnation points may not behave identically on all platforms and compilers. Pathline positions and times should be compared with a tolerance suited to the flow solution.

### Rules for tie-breaking time

In this section, "tracking time" refers to a requested `TRACKTIMES` output time (not MODPATH 7's elapsed tracking-time axis described [above](#arrow-of-time)).

Where a computed time is within a relative tolerance of a given time, such as a time step end or a tracking time, the computed time moves to the given time.

This may move the particle's clock very slightly. Its position is still computed from the unmoved time.

Once times are equal, simultaneous events are reported in a fixed [order](#rules-for-tie-breaking-events).

### Rules for tie-breaking space

Where numerical error could decide a particle's discrete position, such as whether it starts on its exit face, which cell or subcell contains it, or whether it is above or below the water table, the computed value snaps to the user- or model-specified geometry:

- A particle on (or clamped onto) the face it exits through exits in exactly zero time with Pollock's method and along vertical faces with the ternary method. On a ternary lateral face, particles are nudged slightly inward and take a tiny nonzero time. Travel times are never negative.
- A particle within tolerance of the cell's saturated top is considered wet, not dry, and tracked normally.

Choosing among several exit faces is not a snap, but a fixed order. Rectilinear exit solutions within tolerance of one another are tie-broken in the order x, then y, then z, in the cell's local frame. With the ternary method, lateral faces take precedence over vertical faces, and among a subcell's lateral faces, the cell face takes precedence over internal edges. So a particle reaching a cell corner leaves through the cell face of the subcell it is in.

A particle on the line from a cell's center to a vertex, between two ternary subcells, goes into the one on the left, looking from the center toward the vertex. A particle at the center goes into the subcell the velocity there points into.

### Rules for tie-breaking events

Simultaneous events of different types occur in the following order:

1. release
2. tracking time
3. entering a weak sink (forward) or weak source (backward) cell, crossing the water table (dropping to or exiting through it), or exiting a cell
4. time step
5. termination

A particle can pass through several cells at the same time, so events in the third group can repeat, in the order the particle visits the cells.

This follows the general principle that events on a boundary belong to the earlier side in tracking order, i.e. should be reported as soon as possible.

For example,

- a tracking time coincident with the release is reported at the release point, before the particle drops, moves or terminates;
- a tracking time coincident with a cell exit is reported in the cell being left, before the exit record;
- a cell exit coincident with a time step boundary occurs before the time step event; both belong to the step just tracked rather than the next step.

Releases scheduled by period block when tracking enters a time step are an exception: they are credited to the new step rather than the previous one.

![Priority order for simultaneous particle tracking events](_images/mf6_9_0_prt_tiebreak_event_order.svg)

### Events on boundaries

A number of specific cases have been addressed.

#### Exit steps

Previously, an exit near the end of a time step was reported in whichever step roundoff placed it. An exit just after the step end came after a time step record in the cell being left.

Now an exit within the tolerance of the step end, on either side, moves onto it. The exit belongs to the step just tracked, whose flow brought the particle to the face. The time step record follows the exit, in the new cell.

Moving exits from both sides puts every platform at exactly the step end, so the next subcell starts from the same place and time.

![Tie-breaking cell exits near a time step boundary](_images/mf6_9_0_prt_tiebreak_exit_steps.svg)

#### End times

Time step ends and the simulation end are sums of step or period lengths, and a stop time from `STOPTRAVELTIME` is release time plus travel time. Any of them can fall just short of the value expected. Ten periods of 0.1 end at 0.9999999999999999, and 0.7 + 0.1 is 0.7999999999999999. Previously, a tracking time of 1.0 or 0.8, or a release time of 1.0, fell after the end and was missed, or a time at an intermediate step boundary landed in the next step. This happened on every platform, and was common with fractional period or step lengths.

Now each time step end (including the simulation end) moves onto a tracking or release time within the tolerance after it. A stop time from `STOPTRAVELTIME` moves onto a tracking time within the tolerance after it, but not past `STOPTIME`. A stop time from `STOPTIME` does not move.

Without `EXTEND_TRACKING`, a warning gives the number of tracking times after the simulation end (or before `t = 0` when tracking backward).

![Tie-breaking computed simulation end times and stop times](_images/mf6_9_0_prt_tiebreak_end_times.svg)

#### Particles starting on an exit face

A particle on the face it exits through, such as one released there, should exit at once. Its travel time is the log of a ratio of velocities, which is exactly 1 on the face. Some compilers replace the division with multiplication by a reciprocal, which can give a ratio just under 1 and a travel time of about 1e-16, negative or positive. Previously, a negative travel time made times decrease, and moved tracking times into the wrong cell or lost them.

Now such a particle exits in exactly zero time, and travel times are never negative. Affected builds include Intel ifx with default options and gfortran with `-ffast-math`. Other builds are unchanged.

![Immediate zero-time exit for a particle starting on its exit face](_images/mf6_9_0_prt_tiebreak_exit_at_once.svg)

#### Particles moving along subcell edges

A ternary particle moving exactly along an internal edge between subcells, for instance on a line of symmetry, can only reach another face at a corner. Previously, roundoff there could make every face reject the exit, and the particle was terminated with status 9.

Now, when no face finds an exit, the particle exits at the corner it is moving toward. A particle approaching a stagnation point still ends with status 9.

![Ternary particle moving along an internal subcell edge toward a corner](_images/mf6_9_0_prt_tiebreak_move_along.svg)

#### Particles released on subcell edges

Lines from a cell's center to its vertices are the internal edges between subcells. Previously, a particle released on one, or within roundoff of it, could fall just outside both neighboring subcells, and the simulation stopped with "initial triangle not found". Now the particle goes into one of the two, by a fixed [rule](#rules-for-tie-breaking-space).

![Deterministic ternary subcell selection on internal edges and at the cell center](_images/mf6_9_0_prt_tiebreak_fall_in_line.svg)

#### Exits at cell corners

A particle reaching a cell corner reaches two or three faces at once. Previously, each face's exit time was computed from its own velocities, so they differed by roundoff, and the difference picked which neighbor the particle visited, for little or no time, on the way to the diagonal cell. With the ternary method, roundoff could also put the crossing just past the end of the cell face, ruling that face out.

Now exit times within roundoff of each other are tied, and the tie goes by a fixed [order](#rules-for-tie-breaking-space): x, then y, then z, or with the ternary method, the cell face of the subcell the particle is in. A ternary crossing within roundoff of the corner is moved onto it. The particle still visits a neighbor on the way, for zero time with Pollock's method or a tiny nonzero time with the ternary method.

One case remains. Positions are rounded to model coordinates between cells. With large coordinates, a particle following the line from a ternary cell's center to a corner can land on either side of it in the next cell, so roundoff can still pick the neighbor there.

![Tie-breaking exits at a cell corner in rectilinear and ternary methods](_images/mf6_9_0_prt_tiebreak_sit_in_corner.svg)

## Cyclic pathlines

Particles may become trapped in a closed curve. Flow with XT3D or ghost nodes can circulate around a vertex, against the head gradient. This is a numerical artifact. Variable-density flow, by comparison, can have physical convection cells.

To prevent indefinite cycling, PRT now attempts to detect particles retracing their prior paths. Before MODFLOW 6.9.0, cycle detection was off by default (`CYCLE_DETECTION_WINDOW` defaulted to 0). It is now on by default, checking the last 50 cell or subcell exits (`CYCLE_DETECTION_WINDOW` defaults to 50). If a cyclic path is detected, the particle terminates with status 9 and a warning.

A cyclic pathline is defined as one in which a particle exits the same cell or subcell through the same face at a rate that would repeat more than 1000 times before the time step ends. A particle on a slower cycle may therefore continue to completion. Because detection only checks the configured window of recent exits, a cycle with more exits than the window is missed; on a coarse grid a particle in a convection cell may be terminated, while on a fine grid it may continue.

**Note**: Status 9, and the tracking algorithm in general, cannot distinguish physical cycles from numerical ones. Where flow should not circulate, a cycle points to a numerical problem. Time steps can be made shorter to increase the tolerance for cyclic pathlines.

## Ternary method accuracy

The ternary method previously determined whether to compute position in a subcell with an exponential or linear formula based on the velocity gradient. Just above the threshold, the exponential formula subtracts two large, nearly equal numbers and can encounter substantial error. This situation is common in nearly uniform flow. Cell exits could then be missed, or particles could get stuck in indefinite [loops](#cyclic-pathlines).

Starting in MODFLOW 6.9.0, PRT uses a new formula that maintains precision for any velocity gradient.

![Ternary position error versus relative velocity gradient](_images/prt-ternary-cliff.png)

Results in nearly uniform flow may change slightly; elsewhere they change only by roundoff.
