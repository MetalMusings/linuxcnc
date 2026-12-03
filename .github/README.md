# S-curve acceleration for LinuxCNC (branch `scurve`)

This fork adds `scurvemod`, a jerk-limited trajectory planner, loaded in
place of the standard one. Acceleration ramps up and down smoothly (an
S-curve speed profile) instead of switching on and off, which shakes the
machine less. Every axis stays within its velocity, acceleration and jerk
limits, also through corner blends, feed override, pause, abort and
running backwards. Threading (G33, G76), rigid tapping (G33.1) and feed
per revolution (G95) follow the spindle within the same limits. It has
been tested on a plasma table (XY, EtherCAT) and on a lathe.

In the INI file, select the planner and give each axis a jerk limit
(mm/s³, or in/s³):

    [TRAJ]
    TPMOD = scurvemod

    [AXIS_X]
    MAX_JERK = 100000

`[TRAJ]MAX_LINEAR_JERK` sets the jerk for axes without their own
`MAX_JERK`. A jerk 20 to 70 times `MAX_ACCELERATION` is a reasonable
start.

In the G-code, use `G64 P<tolerance>`: corners are blended within that
distance of the programmed path. `G64` without P has no tolerance;
`G61` stops exactly at each corner.

It behaves like the standard planner where an operator would notice: a
rapid and a feed move meet at rest, single block stops at the end of each
block, the max velocity slider at 0 holds the motion, and a thread or
rigid tap too fast for the axis stops with an error. On a running
machine, `halcmd show pin scurvemod` shows how close the axes came to
their limits; `scurvemod.limit-count` stays 0.

More about the planner, its limits and its tests in
[src/emc/scurve/README.md](https://github.com/MetalMusings/linuxcnc/blob/scurve/src/emc/scurve/README.md).
The rest of the code is LinuxCNC; see its
[README](https://github.com/MetalMusings/linuxcnc/blob/scurve/README.md) for building and running it.
