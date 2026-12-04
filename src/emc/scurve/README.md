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

## Limits

The planner can also be chosen with `linuxcnc -t scurvemod config.ini`.
The limits come from the INI:

| limit        | from                                                         |
|--------------|--------------------------------------------------------------|
| velocity     | `[AXIS_n]MAX_VELOCITY`, `[TRAJ]MAX_LINEAR_VELOCITY`, F word   |
| acceleration | `[AXIS_n]MAX_ACCELERATION`                                   |
| jerk         | `[AXIS_n]MAX_JERK`, else `[TRAJ]MAX_LINEAR_JERK`             |

A jerk that is not set, or that is higher than the acceleration reached in
one servo cycle, is taken as `MAX_ACCELERATION / servo period`, which
gives the trapezoidal profile as the servo sees it. `PLANNER_TYPE` is not
used by this module.

On a kinematics that is not the identity, canon lowers each move's
velocity and acceleration to what the joints can follow; the jerk comes
down in the same ratio. A corner blend between lines keeps its curvature
and its acceleration along the path to the same share of the axis limits
as the lower of its two lines. Canon's acceleration for an arc is taken
on the chord, so an arc does not tell its share: a blend next to one
keeps to the line's share, and one between two arcs to the axis limits.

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
  bounds of its first three derivatives.
* `sc_plan.c`: the queue. Corners within the tolerance get a quintic blend
  of up to half of each move; a rapid and a feed move are not blended,
  and meet at rest. The path is cut into pieces, and pieces with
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

## Tests

    src/emc/scurve/test/run-tests.sh [-v]

runs random tests of the profiles and a simulation of whole programs with
override changes and pauses, running back and forwards again, threads,
rigid taps against a simulated spindle and joint interpolated moves, checking the axis motion by
differences of positions against the limits. On a running LinuxCNC:

    tests/trajectory-bench/run.py -p tp0,tp1,sc

compares the planners on the same programs (see its README). The
LinuxCNC test tests/motion/scurve-io checks at-speed waits, the
synchronized outputs and a locking indexer with this planner;
tests/motion/spindle-sync-scurve,
tests/motion/spindle-angle-offset, tests/ptp-robot and
tests/twp-native-ptp pass with `TPMOD = scurvemod` added to their INI.
The whole LinuxCNC test suite, run with `TPMOD=scurvemod` exported,
passes but for tests/abort/g64/g64, which expects the standard planner's
blend for `G64` without P.
