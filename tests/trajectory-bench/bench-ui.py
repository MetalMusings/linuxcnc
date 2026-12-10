#!/usr/bin/env python3
# Display stand-in for the trajectory bench: runs one program with the
# commanded axis positions sampled, then shuts LinuxCNC down.
#   BENCH_NGC      program to run
#   BENCH_OUT      where the samples go
#   BENCH_OVERRIDE feed override, default 1
#   BENCH_EVENTS   things to do while it runs, seconds after the start:
#                  "0.5:pause,1.5:resume,2:feed:0.3,3:abort,4:run,5:step",
#                  reverse and forward set the direction (while paused);
#                  feed steps after the program has finished are dropped
import os
import subprocess
import sys
import time

import linuxcnc

ngc = os.environ["BENCH_NGC"]
out = os.environ["BENCH_OUT"]
override = float(os.environ.get("BENCH_OVERRIDE", "1"))
events = []
for ev in filter(None, os.environ.get("BENCH_EVENTS", "").split(",")):
    f = ev.split(":")
    events.append((float(f[0]), f[1], f[2:]))
events.sort()

c = linuxcnc.command()
s = linuxcnc.stat()
e = linuxcnc.error_channel()


def wait(cond, timeout=10.0):
    t0 = time.time()
    while time.time() - t0 < timeout:
        s.poll()
        if cond():
            return True
        err = e.poll()
        if err:
            print("bench-ui: %s" % (err[1],), file=sys.stderr)
        time.sleep(0.01)
    return False


def fail(msg):
    print("bench-ui: " + msg, file=sys.stderr)
    sys.exit(1)


if not wait(lambda: True):
    fail("no status")
c.state(linuxcnc.STATE_ESTOP_RESET)
c.state(linuxcnc.STATE_ON)
if not wait(lambda: s.task_state == linuxcnc.STATE_ON):
    fail("machine does not turn on")
c.mode(linuxcnc.MODE_AUTO)
wait(lambda: s.task_mode == linuxcnc.MODE_AUTO)
c.feedrate(override)
c.program_open(ngc)
time.sleep(0.2)

# the cycles of the run only, not those of the start up
for fn in ("controller", "command-handler"):
    subprocess.run(["halcmd", "setp", "motion-%s.tmax" % fn, "0"], capture_output=True)
sampler = subprocess.Popen(["halsampler"], stdout=open(out, "w"))
time.sleep(0.2)
c.auto(linuxcnc.AUTO_RUN, 0)
t_start = time.time()
wait(lambda: s.interp_state != linuxcnc.INTERP_IDLE, 5.0)


def finished():
    s.poll()
    return s.interp_state == linuxcnc.INTERP_IDLE and s.queue == 0 and s.inpos


for at, what, args in events:
    # feed steps past the end of the program are dropped, the others
    # (a run after an abort) waited for
    while time.time() - t_start < at:
        if what == "feed" and finished():
            break
        time.sleep(0.002)
    if what == "feed" and time.time() - t_start < at:
        continue
    if what == "pause":
        c.auto(linuxcnc.AUTO_PAUSE)
    elif what == "resume":
        c.auto(linuxcnc.AUTO_RESUME)
    elif what == "feed":
        c.feedrate(float(args[0]))
    elif what == "abort":
        c.abort()
    elif what == "run":
        # again from the start, once it is idle
        wait(lambda: s.interp_state == linuxcnc.INTERP_IDLE and s.inpos, 10.0)
        c.mode(linuxcnc.MODE_AUTO)
        wait(lambda: s.task_mode == linuxcnc.MODE_AUTO)
        c.auto(linuxcnc.AUTO_RUN, 0)
        wait(lambda: s.interp_state != linuxcnc.INTERP_IDLE, 5.0)
    elif what == "step":
        c.auto(linuxcnc.AUTO_STEP)
    elif what == "reverse":
        c.auto(linuxcnc.AUTO_REVERSE)
    elif what == "forward":
        c.auto(linuxcnc.AUTO_FORWARD)
    elif what == "setp":
        # a HAL pin, e.g. ini.x.max_jerk, as an operator might change it
        subprocess.run(["halcmd", "setp", args[0], args[1]], check=True)
    else:
        fail("unknown event " + what)
ok = wait(lambda: s.interp_state == linuxcnc.INTERP_IDLE and s.queue == 0
          and s.inpos, 3600.0)
time.sleep(0.3)
# the longest motion controller and command handler cycles, planner included
tmax = " ".join(subprocess.run(["halcmd", "getp", "motion-%s.tmax" % f],
                               capture_output=True, text=True).stdout.strip()
                for f in ("controller", "command-handler"))
with open(out + ".tmax", "w") as f:
    f.write(tmax + "\n")
sampler.terminate()
sampler.wait()
err = e.poll()
while err:
    print("bench-ui: %s" % (err[1],), file=sys.stderr)
    err = e.poll()
if not ok:
    fail("program did not finish")
c.state(linuxcnc.STATE_OFF)
sys.exit(0)
