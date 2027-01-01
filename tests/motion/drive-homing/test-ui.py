#!/usr/bin/env python3
# HOME_BY_DRIVE: the drive homes by its own method while motion has the
# joint released.  The test is the drives: on joint.N.drive-home each one
# moves to its switch, and its position there becomes 0 (a drive's home
# offset).  Motion follows it, takes the joint back there, makes it
# HOME_OFFSET and moves to HOME.  A gantry's sides home each to its own
# switch.

import linuxcnc
import hal
import os
import sys
import time

ini = sys.argv[sys.argv.index("-ini") + 1] if "-ini" in sys.argv else ""
kind = "apart" if "apart" in os.path.basename(ini) else "gantry"
h = hal.component("test-ui")
for j in range(3):
    h.newpin("pos-%d" % j, hal.Type.REAL, hal.Dir.OUT)
    h.newpin("homing-%d" % j, hal.Type.BOOL, hal.Dir.OUT)
    h.newpin("running-%d" % j, hal.Type.BOOL, hal.Dir.OUT)
    h.newpin("homed-%d" % j, hal.Type.BOOL, hal.Dir.OUT)
    h.newpin("error-%d" % j, hal.Type.BOOL, hal.Dir.OUT)
    h.newpin("home-%d" % j, hal.Type.BOOL, hal.Dir.IN)
h.ready()
os.system("halcmd source ./postgui.hal")

c = linuxcnc.command()
s = linuxcnc.stat()
e = linuxcnc.error_channel()

SWITCH = [30.0, -20.0, -20.5]   # where each drive finds its switch
SPEED = 100.0                   # the drives' homing speed, mm/s
START_DELAY = 0.2               # a drive starts this long after the request


def fail(msg):
    print("FAIL (%s): %s" % (kind, msg))
    sys.exit(1)


def pin(name):
    return hal.get_value(name)


class Drive:
    """a drive that homes by itself when joint.N.drive-home is true"""

    def __init__(self, j):
        self.j = j
        self.state = "idle"
        self.fail = False       # end this homing with an error
        self.stale = False      # show homed before it starts (a CiA 402
                                # drive entering homing mode can)
        self.t = 0.0

    def step(self, now, dt):
        j = self.j
        if self.state == "idle":
            if h["home-%d" % j]:
                self.state, self.t = "starting", now
                if self.stale:
                    h["homed-%d" % j] = 1
        elif self.state == "starting":
            # homed and error are still what the last homing left
            if now - self.t >= START_DELAY:
                h["pos-%d" % j] = pin("joint.%d.motor-pos-fb" % j)
                h["homing-%d" % j] = 1
                h["homed-%d" % j] = 0
                h["error-%d" % j] = 0
                h["running-%d" % j] = 1
                self.state = "moving"
        elif self.state == "moving":
            p, target = h["pos-%d" % j], SWITCH[j]
            d = SPEED * dt
            if abs(target - p) <= d:
                h["running-%d" % j] = 0
                if self.fail:
                    h["pos-%d" % j] = target
                    h["error-%d" % j] = 1
                else:
                    h["pos-%d" % j] = 0.0   # the drive's home offset
                    h["homed-%d" % j] = 1
                self.state = "done"
            else:
                h["pos-%d" % j] = p + (d if target > p else -d)
        elif self.state == "done":
            if not h["home-%d" % j]:
                h["homing-%d" % j] = 0
                self.state = "idle"


drives = [Drive(j) for j in range(3)]
last = [time.time()]
watch = []   # checks run while the drives step: (function)


def step():
    now = time.time()
    dt = now - last[0]
    last[0] = now
    for d in drives:
        d.step(now, dt)
    for w in watch:
        w()


def wait(cond, what, timeout=10.0):
    t = time.time()
    while time.time() - t < timeout:
        step()
        if cond():
            return
        time.sleep(0.005)
    fail("timed out waiting for " + what)


def hold(seconds):
    t = time.time()
    while time.time() - t < seconds:
        step()
        time.sleep(0.005)


def errors():
    out = []
    while True:
        m = e.poll()
        if not m:
            return out
        out.append(m[1])


def near(a, b, eps=1e-6):
    return abs(a - b) < eps


def idle(j):
    return pin("joint.%d.home-state" % j) == 0 and not pin("joint.%d.homing" % j)


def machine_on():
    c.state(linuxcnc.STATE_ESTOP_RESET)
    c.state(linuxcnc.STATE_ON)
    wait(lambda: (s.poll(), s.task_state == linuxcnc.STATE_ON)[1], "machine on")


def joint_mode():
    c.mode(linuxcnc.MODE_MANUAL)
    c.wait_complete()
    c.teleop_enable(0)
    c.wait_complete()


def check_homed(j, motor):
    """at HOME, and the joint's motor position shows where the drive put
    its zero"""
    if not pin("joint.%d.homed" % j):
        fail("joint %d not homed" % j)
    if pin("joint.%d.released" % j) or pin("joint.%d.drive-home" % j):
        fail("joint %d still released or asked to home" % j)
    if not near(pin("joint.%d.motor-pos-fb" % j), motor, 1e-4):
        fail("joint %d motor position %.6f, expected %.6f"
             % (j, pin("joint.%d.motor-pos-fb" % j), motor))


machine_on()
joint_mode()
errors()

if kind == "apart":
    # the gantry's sides in different home sequences: joint 1 cannot be
    # released without joint 2, and the homing is aborted
    c.home(-1)
    t = time.time()
    got = []
    while time.time() - t < 10 and not any("without joint 2" in g for g in got):
        step()
        got += errors()
        time.sleep(0.005)
    if not any("Can't release joint 1 without joint 2." in g for g in got):
        fail("no refusal for joint 1 alone (got %r)" % got)
    wait(lambda: all(idle(j) for j in range(4)), "the homing to stop")
    hold(0.1)
    for j in range(4):
        if pin("joint.%d.homed" % j):
            fail("joint %d homed after the abort" % j)
        if pin("joint.%d.released" % j):
            fail("joint %d still released after the abort" % j)
    if pin("joint.1.drive-home") or pin("joint.2.drive-home"):
        fail("a gantry drive was asked to home")
    print("PASS (apart)")
    sys.exit(0)

# A homed pin left from an earlier homing does not count, nor one that
# shows up after the request, before the drive has started
h["homed-0"] = 1
drives[1].stale = True

moved = {"j0": False}


def follows():
    # while a drive homes its joint is released: the command is the
    # feedback, there is no following error, and the position moves
    for j in range(3):
        if pin("joint.%d.drive-home" % j) and drives[j].state == "moving":
            if not pin("joint.%d.released" % j):
                fail("joint %d not released while its drive homes" % j)
            if not near(pin("joint.%d.pos-cmd" % j), pin("joint.%d.pos-fb" % j), 0.2):
                fail("joint %d command %.4f, feedback %.4f while released"
                     % (j, pin("joint.%d.pos-cmd" % j), pin("joint.%d.pos-fb" % j)))
            if j == 0 and abs(pin("joint.0.pos-fb")) > 5.0:
                moved["j0"] = True


watch.append(follows)
c.home(-1)
wait(lambda: pin("joint.0.drive-home"), "joint 0 asked to home")
hold(START_DELAY / 2)
if pin("joint.0.homed") or not pin("joint.0.drive-home"):
    fail("joint 0 done on a homed pin from before")
wait(lambda: pin("joint.1.drive-home"), "joint 1 asked to home")
hold(START_DELAY / 2)
if pin("joint.1.homed") or not pin("joint.1.drive-home"):
    fail("joint 1 done on a homed pin before its drive started")
wait(lambda: (s.poll(), all(s.homed[:4]))[1], "all homed")
watch.remove(follows)
if not moved["j0"]:
    fail("motion did not follow joint 0 while its drive homed")
hold(0.2)

# HOME_OFFSET where the drive stands at 0, then HOME: motor = HOME - HOME_OFFSET
check_homed(0, 0.0 - 5.0)
check_homed(1, 10.0 + 2.0)
check_homed(2, 10.0 + 2.0)
s.poll()
if not near(s.joint[1]["input"], 10.0, 1e-4) or not near(s.joint[2]["input"], 10.0, 1e-4):
    fail("gantry sides at %.6f and %.6f, expected 10" % (s.joint[1]["input"], s.joint[2]["input"]))

# a failed homing: aborted, not homed, the joint taken back
joint_mode()
c.unhome(0)
c.wait_complete()
drives[0].fail = True
c.home(0)
wait(lambda: pin("joint.0.home-state") != 0, "joint 0 homing again")
wait(lambda: idle(0), "the failed homing to stop")
hold(0.1)
if pin("joint.0.homed") or pin("joint.0.released") or pin("joint.0.drive-home"):
    fail("joint 0 homed, released or asked to home after a drive error")

# the error is left from the failed homing: the next one still works
drives[0].fail = False
if not pin("joint.0.drive-home-error"):
    fail("the test's drive did not keep its error")
c.home(0)
wait(lambda: pin("joint.0.drive-home"), "joint 0 asked to home once more")
hold(START_DELAY / 2)
if idle(0):
    fail("an error pin left from before aborted the homing")
wait(lambda: pin("joint.0.homed"), "joint 0 homed once more")
hold(0.2)
check_homed(0, 0.0 - 5.0)

print("PASS (gantry)")
sys.exit(0)
