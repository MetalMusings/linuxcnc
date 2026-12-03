#!/usr/bin/env python3
#
# Runs io.ngc with scurvemod and samples the axes, the outputs, at-speed and
# the indexer lock every servo cycle, see README.

import linuxcnc
import linuxcnc_util
import hal

import os
import sys
import time

GCODETIMEOUT = 120   # Max seconds for the gcode program to run
DT = 0.001           # [EMCMOT]SERVO_PERIOD, s

# sampler field order, see sample.hal
LINE, X, Y, A, DOUT0, DOUT1, AOUT0, ATSPEED, UNLOCK, UNLOCKED = range(10)

# axis limits from test.ini: velocity, acceleration, jerk
LIMITS = {X: (500, 1500, 30000), Y: (500, 1500, 30000), A: (360, 1800, 36000)}
AT = 0.25            # mm, how near a corner a synchronized output may change:
                     # where the blend into the next move starts

failures = []


def check(what, cond, detail=""):
    print(("ok   " if cond else "FAIL ") + what + (": " + str(detail) if detail else ""))
    if not cond:
        failures.append(what)


ngcfile = None
for i in range(1, len(sys.argv) - 1):
    if sys.argv[i] == "-ngc":
        ngcfile = sys.argv[i + 1]
if not ngcfile or not os.path.exists(ngcfile):
    print("Missing NGC-file; run with: test-ui.py -ngc ngcfile.ngc")
    sys.exit(1)

h = hal.component("python-ui")
sampler = hal.stream(h, hal.sampler_base, "sfffbbfbbb")
h.ready()

c = linuxcnc.command()
s = linuxcnc.stat()
e = linuxcnc.error_channel()

l = linuxcnc_util.LinuxCNC(command=c, status=s, error=e)
c.state(linuxcnc.STATE_ESTOP_RESET)
c.state(linuxcnc.STATE_ON)
c.home(-1)
c.wait_complete()
l.wait_for_home([1, 1, 1, 1, 0, 0, 0, 0, 0])

c.mode(linuxcnc.MODE_AUTO)
c.program_open(ngcfile)
hal.set_p("sampler.0.enable", "1")
c.auto(linuxcnc.AUTO_RUN, 1)

samples = []
messages = []


def drain():
    while sampler.readable:
        samples.append(sampler.read())
    err = e.poll()
    if err:
        messages.append(err[1])


# wait for the program to leave idle first: on a busy machine it may not
# have started yet, and the loop below would end at once with no samples
start = time.time()
while True:
    drain()
    s.poll()
    if s.interp_state != linuxcnc.INTERP_IDLE:
        break
    if time.time() - start > GCODETIMEOUT:
        print("Timeout waiting for the program to start")
        sys.exit(1)
    time.sleep(0.005)

while True:
    drain()
    s.poll()
    if s.interp_state == linuxcnc.INTERP_IDLE and s.queue == 0:
        break
    if time.time() - start > GCODETIMEOUT:
        print("Timeout waiting for the program to finish")
        sys.exit(1)
    time.sleep(0.005)
time.sleep(0.2)
drain()
hal.set_p("sampler.0.enable", "0")

overruns = hal.get_value("sampler.0.overruns")
print("{} samples, overruns {}".format(len(samples), overruns))
for m in messages[:5]:
    print("message: " + m.strip())
check("no sampler overruns", overruns == 0, "{} overruns".format(overruns))
check("no errors", all("realtime delay" in m for m in messages))

S = samples
N = len(S)
if os.environ.get("SCURVE_IO_DUMP"):
    with open(os.environ["SCURVE_IO_DUMP"], "w") as f:
        for s in S:
            f.write(" ".join(str(v) for v in s) + "\n")


def pos(i, k):
    return S[i][k]


def still(i):
    """No axis moved from sample i - 1 to i."""
    return all(abs(pos(i, k) - pos(i - 1, k)) < 1e-9 for k in (X, Y, A))


def edges(field):
    return [i for i in range(1, N) if S[i][field] != S[i - 1][field]]


def where(i):
    return "X{:.4f} Y{:.4f} A{:.4f}".format(pos(i, X), pos(i, Y), pos(i, A))


# at-speed: nothing moves while the spindle is coming up to speed
waits = []
i = 1
while i < N:
    if not S[i][ATSPEED]:
        j = i
        while j < N and not S[j][ATSPEED]:
            j += 1
        waits.append((i, j))
        i = j
    i += 1
moved = [i for a, b in waits for i in range(a + 1, b) if not still(i)]
check("two at-speed waits", len(waits) >= 2, "{} of {}".format(
    len(waits), ["{:.3f} s".format((b - a) * DT) for a, b in waits]))
check("no motion while not at speed", not moved,
      "moved at " + where(moved[0]) if moved else "")
# and the moves after them went on once at speed
for a, b in waits[:2]:
    go = next((i for i in range(b, N) if not still(i)), None)
    check("moves again after at-speed at " + where(b), go is not None and go - b < 50,
          "{} cycles later".format(go - b if go is not None else None))


def near(i, x, y):
    return abs(pos(i, X) - x) < AT and abs(pos(i, Y) - y) < AT


# synchronized outputs: where the move after them starts
e0 = edges(DOUT0)
check("M62/M63: dout-00 changes twice", len(e0) == 2, str(len(e0)))
if len(e0) == 2:
    check("M62 at the start of G1 X30", S[e0[0]][DOUT0] and near(e0[0], 20, 0), where(e0[0]))
    check("M63 at the start of G1 X50 Y5", not S[e0[1]][DOUT0] and near(e0[1], 40, 5), where(e0[1]))
ea = edges(AOUT0)
check("M67: aout-00 changes once", len(ea) == 1, str(len(ea)))
if ea:
    check("M67 at the start of G1 X40 Y5", abs(S[ea[0]][AOUT0] - 3.5) < 1e-9 and near(ea[0], 30, 0),
          where(ea[0]))

# immediate outputs: with the motion at rest where they are programmed
e1 = edges(DOUT1)
check("M64/M65: dout-01 changes twice", len(e1) == 2, str(len(e1)))
if len(e1) == 2:
    check("M64 at rest at X50 Y5", S[e1[0]][DOUT1] and near(e1[0], 50, 5) and still(e1[0]),
          where(e1[0]))
    check("M65 at rest at X60 Y5", not S[e1[1]][DOUT1] and near(e1[1], 60, 5) and still(e1[1]),
          where(e1[1]))

# locking indexer
eu = edges(UNLOCK)
check("indexer unlocked and locked once", len(eu) == 2, str(len(eu)))
a_moves = [i for i in range(1, N) if abs(pos(i, A) - pos(i - 1, A)) > 1e-9]
check("A moves", bool(a_moves))
if len(eu) == 2 and a_moves:
    # a step from sample i - 1 to i is commanded in cycle i: the last one
    # to A90 in the cycle that locks it again
    check("A moves only while unlocked",
          all(S[i - 1][UNLOCK] and S[i - 1][UNLOCKED] for i in a_moves))
    check("unlocked with X and Y at rest at X60 Y5", near(eu[0], 60, 5), where(eu[0]))
    xy = [i for i in range(eu[0], eu[1] + 1)
          if abs(pos(i, X) - pos(i - 1, X)) > 1e-9 or abs(pos(i, Y) - pos(i - 1, Y)) > 1e-9]
    check("X and Y at rest while unlocked", not xy, where(xy[0]) if xy else "")
    check("locked again at A90, and A at rest from there", abs(pos(eu[1], A) - 90) < 1e-9
          and a_moves[-1] <= eu[1], where(eu[1]))
    first = next(i for i in range(eu[0], N) if S[i][UNLOCKED])
    check("A waits for is-unlocked", a_moves[0] > first and (first - eu[0]) * DT > 0.15,
          "unlocked after {:.3f} s".format((first - eu[0]) * DT))

# limits, from position differences
for k, name in ((X, "X"), (Y, "Y"), (A, "A")):
    p = [s[k] for s in S]
    v = [(p[i] - p[i - 1]) / DT for i in range(1, N)]
    a = [(v[i] - v[i - 1]) / DT for i in range(1, len(v))]
    j = [(a[i] - a[i - 1]) / DT for i in range(1, len(a))]
    lv, la, lj = LIMITS[k]
    rv, ra, rj = max(map(abs, v)) / lv, max(map(abs, a)) / la, max(map(abs, j)) / lj
    check("{} within its limits".format(name), rv <= 1.001 and ra <= 1.001 and rj <= 1.001,
          "v {:.3f} a {:.3f} j {:.3f} of the limits".format(rv, ra, rj))

check("ends at X70 Y0 A90", abs(S[-1][X] - 70) < 1e-6 and abs(S[-1][Y]) < 1e-6
      and abs(S[-1][A] - 90) < 1e-6, where(N - 1))

if failures:
    print("Test Failed")
    sys.exit(1)

print("Completed successfully")
sys.exit(0)
