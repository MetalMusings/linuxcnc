# scurvemod: a jerk limited trajectory planner

A planner module for coordinated motion that keeps every axis within its
velocity, acceleration and jerk limits, blends corners within the G64 P
tolerance and follows feed override, pause and abort without exceeding
those limits.

## Using it

    [TRAJ]
    TPMOD = scurvemod

or `linuxcnc -t scurvemod config.ini`. The limits come from the INI:

| limit        | from                                                         |
|--------------|--------------------------------------------------------------|
| velocity     | `[AXIS_n]MAX_VELOCITY`, `[TRAJ]MAX_LINEAR_VELOCITY`, F word   |
| acceleration | `[AXIS_n]MAX_ACCELERATION`                                   |
| jerk         | `[AXIS_n]MAX_JERK`, else `[TRAJ]MAX_LINEAR_JERK`             |

A jerk that is not set, or that is higher than the acceleration reached in
one servo cycle, is taken as `MAX_ACCELERATION / servo period`, which
gives the trapezoidal profile as the servo sees it. `PLANNER_TYPE` is not
used by this module.

## Not supported yet

Queued but refused with an error message:

* spindle position synchronized motion: G33, G33.1 (rigid tapping), G76
* joint interpolated moves
* running the program backwards (reverse run)

Feed per revolution (G95, velocity sync), spindle at-speed waits, locking
indexers and synchronized digital and analog outputs (M62-M67) are
implemented but not tested yet.

## How it works

* `sc_prof.c`: one dimensional profiles of constant jerk phases. Ramps
  between speeds are time optimal under A and J; every profile ends with
  zero acceleration.
* `sc_geom.c`: lines, arcs and quintic corner blends; the axis limits
  turned into a speed cap and tangential A and J for a piece of path from
  bounds of its first three derivatives.
* `sc_plan.c`: the queue. Corners within the tolerance get a quintic blend
  of up to half of each move. The path is cut into pieces, and pieces with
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
  slider, a pause or new moves change what it may do.
* `scurve.c`: the planner interface motion calls (`tp.h`).

## Tests

    src/emc/scurve/test/run-tests.sh [-v]

runs random tests of the profiles and a simulation of whole programs with
override changes and pauses, checking the axis motion by differences of
positions against the limits. On a running LinuxCNC:

    tests/trajectory-bench/run.py -p tp0,tp1,sc

compares the planners on the same programs (see its README).
