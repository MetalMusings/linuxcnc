#!/usr/bin/env python3

import linuxcnc
import linuxcnc_util
import hal

import time
import sys
import os
import math
import re


INTERPTIMEOUT = 5   # Max 5 seconds to wait for the interpreter
GCODETIMEOUT  = 120  # Max 60 seconds for the gcode file to run12

#
# Sample checks
#
# Fields: line-number, motion-type, feedrate, arc-radius, arc-center-x,
#         arc-center-y, arc-center-z, heading, normal-heading, iscircle,
#         x-pos-cmd, y-pos-cmd, z-pos-cmd
#
# The heading comes from the trajectory planner's tangent and must match the
# direction of travel on every sample. The chord between two samples has the
# direction halfway between them, so it is compared with the mean of the two
# headings; where the heading changes at a stop (it turns to the next segment
# before that starts moving), the chord is that of the second one. A single
# sample may miss where the path turns fast.
#
# The normal must be 90 degrees from the heading on the side the path turns
# to, on arcs and in blends, checked like the heading.
#
# The arc checks use the tag's radius and centre, which stay those of the
# programmed arc in a blend that leaves the circle, and are a few samples out
# of step at a segment change. They fail only on more than ARC_MAXMISSES
# samples in a row. They are made in G17 only: in G18 the tag's centre has X
# and Z swapped.
HEADING_MAXMISSES = 1
ARC_MAXMISSES = 20
RADIUS_TOL = 0.001    # machine units
ANGLE_TOL = 0.001     # degrees, for values computed from the same position
TRAVEL_TOL = 0.01     # degrees, heading against the direction of travel

nsamples = 0
lastsample = None
failed = False
misses = {}

def angle_diff(a, b):
    d = abs(a - b) % 360
    return 360 - d if d > 180 else d

def check(name, ok, message, maxmisses=ARC_MAXMISSES):
    """Count a miss of check name; return False once it misses too often."""
    if ok:
        misses[name] = 0
        return True
    misses[name] = misses.get(name, 0) + 1
    if misses[name] == maxmisses + 1:
        print("FAIL {} for more than {} samples: {}".format(name, maxmisses, message))
        return False
    return True

# The axes of the heading in each plane: (horizontal, vertical) sample index
PLANE_AXES = {17: (10, 11), 18: (12, 10), 19: (11, 12)}
planes = {}   # ngc line number -> active plane (17, 18 or 19)

def read_planes(ngcfile):
    """The active plane on each line of the program."""
    plane = 17
    with open(ngcfile) as f:
        for number, line in enumerate(f, 1):
            for word in re.findall(r"G\s*(1[789])(?![0-9.])", line.split(";")[0].upper()):
                plane = int(word)
            planes[number] = plane

def check_arc(sample):
    """Radius and normal of a G17 G2/G3 against the position."""
    expected_radius = sample[3]
    cx, cy = sample[4], sample[5]
    normal_heading = sample[8]
    x, y = sample[10], sample[11]

    ok = True
    actual_radius = math.hypot(x - cx, y - cy)
    ok &= check("radius", abs(actual_radius - expected_radius) <= RADIUS_TOL,
                "expected {}, got {:.6f}".format(expected_radius, actual_radius))

    # The normal points from the tool to the center
    angle_to_center = math.degrees(math.atan2(cy - y, cx - x))
    ok &= check("normal", angle_diff(angle_to_center, normal_heading) <= ANGLE_TOL,
                "expected {:.4f}, got {:.4f}".format(angle_to_center, normal_heading))
    return ok

def check_side(sample1, sample2):
    """The normal is 90 degrees from the heading, on the side the path turns to."""
    turn = (sample2[7] - sample1[7] + 180) % 360 - 180
    if abs(turn) < 1e-6 or abs(turn) > 90:
        return True  # not turning, or a new segment at a stop
    expected = sample2[7] + (90 if turn > 0 else -90)
    return check("side", angle_diff(expected, sample2[8]) <= ANGLE_TOL,
                 "line {} G{}: heading {:.4f}, turn {:.4f}, normal {:.4f}".format(
                     sample2[0], sample2[1] // 10, sample2[7], turn, sample2[8]),
                 HEADING_MAXMISSES)

def check_travel(sample1, sample2):
    """The heading against the direction between two positions."""
    ih, iv = PLANE_AXES[planes.get(sample2[0], 17)]
    dh = sample2[ih] - sample1[ih]
    dv = sample2[iv] - sample1[iv]
    if math.hypot(dh, dv) < 1e-9:
        return True  # no movement in the plane, no direction
    travel = math.degrees(math.atan2(dv, dh))
    h1, h2 = math.radians(sample1[7]), math.radians(sample2[7])
    mean = math.degrees(math.atan2(math.sin(h1) + math.sin(h2),
                                   math.cos(h1) + math.cos(h2)))
    error = min(angle_diff(travel, mean), angle_diff(travel, sample2[7]))
    return check("heading", error <= TRAVEL_TOL,
                 "line {} G{}: heading {:.4f}, travel {:.4f}".format(
                     sample2[0], sample2[1] // 10, sample2[7], travel),
                 HEADING_MAXMISSES)

def parse_sample(sample):
    """Check one sample against the one before it. Return False on failure."""
    print("{:6d} {}".format(nsamples, sample))
    if sample[1] not in (0, 10, 20, 30):
        return True
    ok = True
    if sample[1] in (20, 30) and planes.get(sample[0], 17) == 17:
        ok &= check_arc(sample)
    if lastsample is not None:
        ok &= check_travel(lastsample, sample)
        if lastsample[0] == sample[0]:
            ok &= check_side(lastsample, sample)
    return ok

#
# Sample collection routine
#
def read_sample():
    global nsamples, lastsample, failed
    sample = sampler.read()
    if None == sample:
        print("Error: read_sample() read None (readable={}, depth={})".format(sampler.readable, sampler.depth))
        sys.exit(1)
    if sample != lastsample and 0 != sample[0]: # Don't handle duplicates and non-gcode
        if not parse_sample(sample):
            print("Test Failed at sample", nsamples)
            failed = True
        nsamples += 1
        lastsample = sample

#
# Test the command line arguments. It should have a .ngc file we can read
#
ngcfile = None
# Crudely parse command like args to find: -ngc file
for i in range(1, len(sys.argv)-1):
    if "-ngc" == sys.argv[i]:
        ngcfile = sys.argv[i+1]
        break

if not ngcfile:
    print("Missing NGC-file; run with: test-ui.py -ngc ngcfile.ngc")
    sys.exit(1)

if not os.path.exists(ngcfile):
    print("NGC-file '{}' does not exist".format(ngcfile))
    sys.exit(1)
read_planes(ngcfile)

#
# Setup a hal component and connect to the sampler stream
#
h = hal.component("python-ui")
sampler = hal.stream(h, hal.sampler_base, "ssfffffffbfff")
h.ready()

#
# connect to LinuxCNC
#

c = linuxcnc.command()
s = linuxcnc.stat()
e = linuxcnc.error_channel()

l = linuxcnc_util.LinuxCNC(command=c, status=s, error=e)
# Enable machine
c.state(linuxcnc.STATE_ESTOP_RESET)
c.state(linuxcnc.STATE_ON)

# Home all joints
c.home(-1)
c.wait_complete()
l.wait_for_home([1, 1, 1, 0, 0, 0, 0, 0, 0])

#
# Setup to run GCode program
#
c.mode(linuxcnc.MODE_AUTO)
c.program_open(ngcfile)

# Enable sampling
hal.set_p("sampler.0.enable", "1")

# Start the GCode
c.auto(linuxcnc.AUTO_RUN, 1)

# Wait for the interpreter to start running the program
start = time.time()
while time.time() - start < INTERPTIMEOUT:
    s.poll()
    if s.interp_state != linuxcnc.INTERP_IDLE:
        print("Interpreter active...")
        break
    time.sleep(0.01)
if s.interp_state == linuxcnc.INTERP_IDLE:
    print("Timed out starting interpreter")
    sys.exit(1)

#
# Loop until the program finishes while collecting data
#
start = time.time()
s.poll()
while s.interp_state != linuxcnc.INTERP_IDLE and time.time() - start < GCODETIMEOUT:
    # Continuously drain the sampler buffer
    while sampler.readable:
        read_sample()
    time.sleep(0.01)
    s.poll()

if s.interp_state != linuxcnc.INTERP_IDLE:
    print("Timed out running the GCode program")
    sys.exit(1)

# Disable the sampler
hal.set_p("sampler.0.enable", "0")

# Give RT time to finalize the last sample(s)
time.sleep(0.01)

# Drain any remaining samples
while sampler.readable:
    read_sample()
if failed:
    sys.exit(1)
print("{} samples checked".format(nsamples))
sys.exit(0)

