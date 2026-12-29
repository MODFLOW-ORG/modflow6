# MODFLOW 6.9.0 Particle Tracking (PRT) Model Migration Guide

This document describes significant changes in behavior introduced in MODFLOW 6.9.0. Most changes in 6.9.0 concern tie-breaking.

This document is not a comprehensive list of changes. See the release notes for a complete list.

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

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
- [How the fixes relate](#how-the-fixes-relate)
- [Comparing results](#comparing-results)
  - [With MODFLOW 6.8.x](#with-modflow-68x)
  - [Across compilers and platforms](#across-compilers-and-platforms)
- [What to change](#what-to-change)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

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

PRT also introduces some new tie-breaking rules. Tie-breaking is guided by the general principle that user-specified boundaries take precedence over computed values. Ties that remain go by a fixed order.

### Rules for tie-breaking time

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
3. entering a weak sink cell, dropping to the water table, or exiting a cell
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

Without `EXTEND_TRACKING`, a warning gives the number of tracking times after the simulation end.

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

![Ternary position error versus relative velocity gradient](../_images/prt-ternary-cliff.png)

The new formula keeps gradient terms the linear one dropped, so results in nearly uniform flow change slightly. Elsewhere they change only by roundoff.

### Flow parallel to a cell face

Misplaced parentheses in the exit time for flow parallel to a subcell's cell face, speeding up or slowing down along it, gave wrong travel times or stopped the simulation with "texit is negative". This is fixed.

A division by zero in uniform flow could also stop debug builds.

## How the fixes relate

Some of these problems hid others, and fixing one exposed or caused another.

```mermaid
flowchart TD
    dup["Duplicate tracking times"]
    zero["Exit at once"]
    near["Exit steps"]
    endt["End times"]
    corner["Sit in the corner"]
    cliff["Small velocity gradients"]
    edge["Move along"]
    loops["Particles caught in loops"]
    circ["Closed loops in the flow field"]

    zero -- "hid, on some compilers" --> dup
    near -- "needs the fix for" --> dup
    endt -- "same rule as" --> near
    corner -- "same tolerance as" --> near
    cliff -- "main cause of" --> edge
    edge -- "fix led to" --> loops
    circ -- "also cause" --> loops
```

- A particle released on a face, with a tracking time at release, hit both [exit at once](#exit-at-once) and duplicate tracking times. Some compilers computed the exit at zero time and reported the tracking time twice, once in each cell. Others computed the exit at a tiny negative time, and reported the tracking time once, but in the wrong cell, or not at all. Both fixes are needed for the same output everywhere.
- Moving an exit time onto a tracking time makes them exactly equal, which without the duplicate fix would report the tracking time twice.
- Most spurious status 9 terminations on internal subcell edges come from precision loss at small velocity gradients. The fix for the terminations made some particles loop instead, hanging the simulation. Loop detection now stops them, and the precision fix removes the cause.

## Comparing results

### With MODFLOW 6.8.x

Track output may differ:

- Duplicate tracking time records are gone.
- Tracking times at the release time, the simulation end or a stop travel time are reported, and final records may be slightly later.
- An exit near a time step end or tracking time may move to the other step, or the tracking time to the other cell.
- At an exact cell corner, the neighbor visited may change.
- Particles terminated with status 9 on ternary subcell edges, or treated as dry at the water table, are tracked further.
- Particles that hung the simulation end with status 9 and a warning.
- Ternary results in nearly uniform flow change slightly, elsewhere only by roundoff.
- Models that stopped with "texit is negative" or "initial triangle not found" run.

### Across compilers and platforms

Exact ties now give the same events (cells, reason and status codes, record counts) on every platform. Times and positions still differ by roundoff.

Near-ties do not. Builds give slightly different flow solutions, and a particle near a corner, flow divide or stagnation point can go either way. No tolerance in PRT can remove that. Compare times and positions with a tolerance suited to the flow solution, and expect occasional differences in cells visited near such points.

## What to change

Most models need no input changes. Check post-processing and warnings:

- Scripts that removed duplicate tracking time records, or expected a fixed record count, may need updating. Track files can be shorter.
- A particle reaching an exact cell corner still visits a neighbor, for zero time with Pollock's method and a tiny but nonzero time with the ternary method. To drop those visits, filter exit records whose time is within a small tolerance of the particle's previous exit. Choose a tolerance much shorter than typical cell travel times. This also drops exits from dry cells a particle falls through.
- If a warning reports tracking times after the simulation end, add `EXTEND_TRACKING` to track to them, or remove them.
- If particles end with status 9 and a loop warning, check whether flow should circulate there. If it should, use shorter time steps. To bound tracking time, use `STOPTRAVELTIME`.
- Particles released at the simulated head are now tracked normally. If they are meant to be dry, release them measurably above the water table.
