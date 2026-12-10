# scurvemod: S-curve acceleration for LinuxCNC

scurvemod is a jerk-limited trajectory planner, loaded in place of the
standard one. Acceleration ramps up and down smoothly (an S-curve speed
profile) instead of switching on and off, which shakes the machine less.
Every axis stays within its velocity, acceleration and jerk limits, also
through corner blends, feed override, pause, abort and running backwards.
Threading (G33, G76), rigid tapping (G33.1) and feed per revolution (G95)
follow the spindle within the same limits. It has been tested on a plasma
table (XY, EtherCAT) and on a lathe.

## Quick start

In the INI file, select the planner and give each axis a jerk limit
(mm/s³, or in/s³):

    [TRAJ]
    TPMOD = scurvemod

    [AXIS_X]
    MAX_JERK = 100000

`[TRAJ]MAX_LINEAR_JERK` sets the jerk for axes without their own
`MAX_JERK`. A jerk 20 to 70 times `MAX_ACCELERATION` is a reasonable
start; lower is smoother, higher is faster in short moves.

In the G-code, use `G64 P<tolerance>`: corners are blended within that
distance of the programmed path. `G64` without P has no tolerance and may
round a corner over up to half of each move; `G61` stops exactly at each
corner.

A sharp corner within a small tolerance is stopped at even under G64:
with jerk limited, the speed a blend allows falls with the cube root of
how fast its curvature changes, and round a right angle within 0.05 mm
at 50000 mm/s³ that is some 6 mm/s, which takes longer than the stop.
Each corner takes whichever is quicker.

CAM output that writes curves as many short lines (adaptive clearing,
contours in chords) is smoothed: where lines in a row turn by less than
about 30 degrees, each runs a curve from corner to corner through the
corners, with the tangent and curvature of the circle through each corner
and its neighbours, as long as the curve stays within both lines'
tolerance. The curvature then changes as little as along the curve the
chords came from, instead of rising and falling at every corner, which
under a jerk limit costs speed with the cube of it. Arcs written as
`G2`/`G3` are better still.

## Limits

The planner can also be chosen with `linuxcnc -t scurvemod config.ini`.
The limits come from the INI:

| limit        | from                                                         |
|--------------|--------------------------------------------------------------|
| velocity     | `[AXIS_n]MAX_VELOCITY`, `[TRAJ]MAX_LINEAR_VELOCITY`, F word   |
| acceleration | `[AXIS_n]MAX_ACCELERATION`                                   |
| jerk         | `[AXIS_n]MAX_JERK`, else `[TRAJ]MAX_LINEAR_JERK`             |
| joints       | `[JOINT_n]MAX_VELOCITY`, `MAX_ACCELERATION`, `MAX_JERK` (else `[TRAJ]MAX_LINEAR_JERK`), on a kinematics that is not the identity |

A jerk that is not set, or that is higher than the acceleration reached in
one servo cycle, is taken as `MAX_ACCELERATION / servo period`, which
gives the trapezoidal profile as the servo sees it.

The limits are read again for every move queued, so a change on the
`ini.*` pins (`halcmd setp ini.x.max_jerk 100000`, `ini.traj_max_jerk`,
`ini.0.max_acceleration`, ...) holds from the next move the interpreter
queues; the moves already queued keep theirs.

`G64 R` and `[TRAJ]PLANNER_TYPE`: R0 (type 0) is the trapezoidal profile,
the jerk taken as `MAX_ACCELERATION / servo period`; R0.1 to R1.0 (type
1) are jerk-limited, the value scaling the speed the curvature of the
path allows (`[TRAJ]SCURVE_PEAK_SCALE`, `ini.traj_scurve_peak_scale`):
R0.5 takes corners and curves at half the speed. As in the standard
planner, a change of type waits until the queue has run empty. The type
the machine starts with counts as jerk-limited, since `PLANNER_TYPE`
defaults to 0 in configurations that never meant the trapezoidal
planner; it is followed once it changes. Set `PLANNER_TYPE = 1` for a
`G64 R0` to take effect from the start.

### Joint limits

On a kinematics that is not the identity the planner bounds the joints
itself, along the path it runs, corner blends and smoothed chains
included, and canon no longer caps each move for them (it still reports
where the kinematics cannot reach). It needs the inverse kinematics
only, not a Jacobian from the module: for every piece of the path the
joints' first three derivatives along it come from numerical directional
derivatives of the inverse, differences over a fixed step in the
directions of the path's own derivatives,

    q'   = D P'
    q''  = D P'' + H(P', P')
    q''' = D P''' + 3 H(P', P'') + T(P', P', P')

with D the difference across P, H the second difference and T the third.
D P' is a numerical Jacobian times the tangent, taken in that one
direction instead of a column per axis; H and T carry how the kinematics
bends, which a Jacobian alone leaves out.
The step is fixed (0.02 units), not a share of the piece, so a short blend
is differenced as well as a long line. Where the kinematics shows no bend
at the middle of a piece (a skewed table, a gantry, corexy: any linear
kinematics), D is the same all along it and is applied to what defines
the piece, its line, quintic or arc, whose bounds then come as exactly as
the axes' do. Where it bends (a rotary head, a SCARA), the piece is
sampled at up to 17 points, until q' changes by no more than a quarter
between two, and a bound grows between them by h²/8 times the next
derivative. The joint bounds cap the piece's speed and its tangential
acceleration and jerk exactly as the axis bounds do.

The planner asks the inverse ahead of motion, at points motion will not
run yet, so it does not call `kinematicsInverse`: modules built on
kins_single or switchkins keep the scratch (the seeds of an iterative
inverse) for motion's own calls and write HAL pins from it. It calls
`kinematicsInversePlan` instead (declared in kinematics.h), which those
two frameworks provide on a scratch of their own, writing no pins. A
module of one's own (a .comp) gets the joint bounds by exporting it too,
the same inverse for one that keeps no state between calls; one that
does not export it is not bounded by the planner, and canon caps each
move for it as before.

A piece takes the worst point of its own length. Where the kinematics
bends, a move longer than 1 unit is laid in 8 pieces when their caps
differ by more than a fifth, so a long move whose joints are slow only
in one stretch runs faster elsewhere (a line past the pole of a polar
kinematics in test 24: 2.8 s, against 7.1 s at the pace of its middle).
That is when there is room in the queue for the moves still to come.
Queueing a move costs about 6 µs more on a linear kinematics, and
20-25 µs on one that bends (with a cheap inverse).

`G64` without P sets no tolerance: a blend then takes up to half of each
move, which cuts a corner less than the standard planner does. A change
of pitch between two threading moves stops at the change; the thread
stays in step, and the motion catches up with the spindle after it.

## Monitor pins

The module checks the positions it gives, every cycle, against the axis
limits, and reports on HAL pins:

| pin                          | dir | meaning                                          |
|------------------------------|-----|--------------------------------------------------|
| `scurvemod.limit-count`      | out | cycles an axis went over a velocity, acceleration or jerk limit |
| `scurvemod.vel-ratio-max`    | out | the highest axis velocity seen, as a share of its limit |
| `scurvemod.acc-ratio-max`    | out | the same for the acceleration                   |
| `scurvemod.jerk-ratio-max`   | out | the same for the jerk                           |
| `scurvemod.sync-error`       | out | while following the spindle in a thread, once caught up with it: the motion's distance ahead of where the spindle puts it, else 0 |
| `scurvemod.sync-error-max`   | out | its largest size                                 |
| `scurvemod.reset-max`        | in  | clears the count and the maxima while true       |
| `scurvemod.cycle-time`       | out | seconds the planner took this servo cycle        |
| `scurvemod.cycle-time-max`   | out | the most it took in one cycle                    |
| `scurvemod.queue-time-max`   | out | the most queueing one move took                  |
| `scurvemod.joint-limits`     | out | the planner bounds the joints itself (canon reads it) |
| `scurvemod.kins-failures`    | out | pieces the inverse kinematics failed on; these keep to the axis limits only |

`limit-count` should stay 0; the first time it does not, the module
prints which axis and limit to the log. The ratios read 1.0 at the
limits (the jerk a little over, from rounding). Joint interpolated moves
are left out: their joints keep to the joint limits.

## How it works

* `sc_prof.c`: one dimensional profiles of constant jerk phases. Ramps
  between speeds are time optimal under A and J; every profile ends with
  zero acceleration.
* `sc_geom.c`: lines, arcs and quintic corner blends; the axis limits
  turned into a speed cap and tangential A and J for a piece of path from
  bounds of its first three derivatives. The same for the joints, from
  their bounds (`jointBounds` in sc_plan.c, see Joint limits).
* `sc_plan.c`: the queue. Corners within the tolerance get a quintic blend
  of up to half of each move, where it is quicker than stopping
  (blendPays); a rapid and a feed move are not blended,
  and meet at rest. A chain is not taken where the lines go to and fro
  (the turn at the corner before is the other way) and a blend allows
  more speed (chainPays): lines that zigzag within the tolerance a blend
  cuts across (a planner load test of 800 such lines: 26.1 -> 22.0 s).
  In a chain of lines (chainTry) each line becomes a
  quintic through its corners (or just inside them, where the curve
  through them would leave the tolerance); the last one added ends in
  its own direction with no curvature, and is laid out again to the corner's
  tangent and curvature when the next line continues the chain, while the
  motion is still some runs behind it. The path is cut into pieces, and pieces with
  like limits form runs with zero acceleration between them, where one
  run is faster than slowing down or speeding up at a knot between them. A backward
  pass keeps the highest speed at each run start that still stops at the
  end of the queue. Rises are carried back a bounded number of runs per
  cycle; a drop (a blend at the end of the queue can be a little harder to
  pass than the stop it replaces) is carried back at once to the run the
  motion is in, and a move the motion could no longer slow down for is
  laid out again with a smaller blend or a stop. Each
  run is one profile from its start speed to the speed planned for its
  end, looking up to 24 runs ahead for feed changes. The per cycle
  executor follows the profile, and plans the rest of the run again from
  the current speed and acceleration when the override, the max velocity
  slider, a pause or new moves change what it may do. The slider at 0
  holds the motion; in single block each move ends at rest.
* Spindle synchronized moves. Feed per revolution (G95) caps the speed
  at the spindle speed times the feed. Threading (G33, G76) waits for the
  spindle to be at speed and for its index, then follows
  `start + (revolutions - D offset) * pitch` along the path: a tracking
  profile ramps to the speed that makes up the distance to that target
  and on to the spindle's own speed, landing on the target, and is
  planned again whenever the spindle leaves the course it was planned
  for (by 0.05 % of a revolution, or with a change of acceleration).
  The spindle speed and acceleration come from its position over the last
  10 ms. Where the thread has to slow down for its end, the run's profile
  takes over. A feed hold waits for the end of the synchronized moves.
  A spindle the axes cannot keep up with for 0.1 s stops the program with
  an error, as with the standard planner. A thread after other moves,
  G95 feed moves included, waits for the index again.
* Rigid tapping (G33.1) follows the spindle in, reverses it at the bottom,
  follows it out with its acceleration, reverses it again at the start
  and goes back to the start, all within the axis limits. A spindle too
  fast for the axis on the way in is an error, as for a thread.
* Feed moves after a spindle start or speed change wait for at-speed.
  M62, M63, M67 change their outputs where the next move starts (where
  the blend into it starts). A locking indexer move stops the motion,
  unlocks the joint, waits for is-unlocked, moves and locks it again.
* Joint interpolated moves (G53.4, G53.5, G53.7, G28.5, G30.5 on
  non-trivial kinematics) run the joints along their joint space line at
  the joint limits motion gives, stopping before and after; the pose
  reported is the chord between the world poses.
* Running backwards (AUTO_REVERSE while paused, or a negative adaptive
  feed) goes back along the moves done, kept as long as there is room in
  the queue, with the same limits and blends, and stops where it cannot
  go on back: at an exact stop, a spindle synchronized, joint
  interpolated or indexer move, or the oldest move kept. Synchronized
  outputs are not set again on the way back. Before it starts, a pass
  over the moves kept works out the speeds allowed running back; before
  it runs forwards again, those allowed from there on are worked out
  again.
* `scurve.c`: the planner interface motion calls (`tp.h`).

## Unit-dependent constants

The planner works in machine units and is not told which they are, so a
length written as a number means 25.4 times more on an inch machine.
These are all the constants that are lengths (or speeds, in units/s);
the rest are shares, ratios, revolutions, angles or times. LinuxCNC does
the same elsewhere (KINS_JACOBIAN_STEP in kins_module.h is 1e-3 pose
units, and tpnext's anchors and sync landing are per unit); motion is
not told the units, task alone knows them. Open: lengths that mean the
same on an inch machine. Line numbers
are in sc_plan.c unless marked.

| Constant | Value | What it is | In inches |
|---|---|---|---|
| `SC_KINS_EPS` | 0.02 | difference step for the joint derivatives | 0.5 mm: coarser; on the polar kinematics of test 24 the time differs by one cycle |
| `SC_SPLIT_MIN` | 1.0 | shortest move split on a bending kinematics | 25 mm: moves from 1 to 25 mm are not split |
| `SC_OVER_END` | 1e-6 × (1 + D) | overshoot of a run's end a profile may have | relative for long runs, 1e-6 units for short |
| `SC_TINY` | 1e-12 | zero test on direction components and joint rate bounds (518, 812, 870) | negligible |
| 1e-6 | | shortest blend leg (1809, 1822); room left before a blend starts (1807); shortest rest of a smoothed line (1650); a tap back at its start (2482) | 0.025 µm; negligible |
| 1e-9 | | position comparisons along the path (1514, 1956, 1991, 2779, 2867, 3000); a line or arc of no length, an axis that does not move (sc_geom.c 73, 77, 113, 134, 147, 395) | negligible |
| 1e-12 | | position comparisons along the path (2566, 2773-2779, 2850, 2956, 2980, 3024) | negligible |
| 1e-9, 1e-12 | | added to speeds compared with caps (1328, 1418, 1427, 1976, 2026-2027, 2348, 2353, 2817-2819, 2927-2933, 3056) | negligible |
| 1e-12 | | floor of the position sync tolerance (2204) | negligible |
| 1e-12 | | a helix with no pitch (sc_geom.c 594) | negligible |

Not lengths: `SC_TOL_SHARE`, `SC_JOIN_*`, `SC_CURVE_*`, `SC_SPLIT_GAIN`
(shares); `SC_SYNC_TOL`, `SC_LOCK_REV`, `SC_RSPAN*` and the 0.25 at 2157
(revolutions or shares of them); `SC_SYNC_ATOL` (share of the
acceleration); `SC_OVERRUN_TIME` (seconds); the blend search's 0.97 and
1.0001 and the 0.999 of a piece a blend may take (shares).

## Tests

    src/emc/scurve/test/run-tests.sh [-v]

runs random tests of the profiles and a simulation of whole programs with
override changes and pauses, running back and forwards again, threads,
rigid taps against a simulated spindle, joint interpolated moves and the
joints of a skewed and a polar kinematics (and a long line past the pole
of the polar one, split where the joints let it run faster, and lines
that zigzag within the tolerance, run at the feed), checking
the axis (and joint)
motion by differences of positions against the limits. On a running
LinuxCNC:

    tests/trajectory-bench/run.py -p tp0,tp1,sc

compares the planners on the same programs (see its README). On this
machine (December 2026, 1 ms servo period, 200 mm/s, 2000 mm/s^2 and
50000 mm/s^3 per axis), with tpnext (grandixximo's tpnext-ma, 9ccf9ba3a)
run as `TPMOD = tpnextmod` from its own tree; time in seconds, x where
the jerk limit or the tolerance is broken:

| program             | scurve | tpnext | tp0     | tp1      |
|---------------------|--------|--------|---------|----------|
| adaptive            | 671.70 | 734.78 | 364.86x | 1327.57x |
| tpnext_planner_load | 22.040 | 22.044 | 21.839x | 24.569x  |
| arcs                | 2.151  | 2.132  | 1.988x  | 5.400x   |
| circle_chords       | 1.833  | 2.855  | 1.602x  | 4.758x   |
| exact_stop          | 0.862  | 0.870  | 0.480x  | 0.959x   |
| feed_per_rev        | 3.564  | 3.542  | 3.464x  | 4.183x   |
| fine_spiral         | 3.066  | 4.962  | 2.752x  | 8.105x   |
| helix               | 5.686  | 5.712  | 5.573x  | 11.801   |
| long_line           | 4.280  | 4.299  | 4.200x  | 4.282x   |
| rapids              | 2.576  | 2.576  | 2.407x  | 2.854x   |
| square              | 2.360  | 2.360  | 2.192x  | 2.635x   |
| zigzag              | 5.430  | 5.451  | 3.455x  | 8.685x   |

tp0 runs 20 to 50 times over the jerk limit, tp1 up to 1.5 times. The
longest command handler cycle (samples.txt.tmax) on the other programs
was 11-39 us for scurve, 45-52 us for tpnext (once 204 us, on helix) and
7-23 us for tp0 and tp1; on adaptive 59, 74, 40 and 38 us. Single
maxima of one run each, on a machine with some 25 us of latency. The
LinuxCNC test tests/motion/scurve-io checks at-speed waits, the
synchronized outputs and a locking indexer with this planner;
tests/motion/spindle-sync-scurve,
tests/motion/spindle-angle-offset, tests/ptp-robot and
tests/twp-native-ptp pass with `TPMOD = scurvemod` added to their INI;
tests/kins-limits/swing (a 5axiskins head turned under the tool centre
point) checks the joints against their limits every servo cycle.
The whole LinuxCNC test suite, run with `TPMOD=scurvemod` exported,
passes but for tests/abort/g64/g64, which expects the standard planner's
blend for `G64` without P.
