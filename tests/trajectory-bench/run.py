#!/usr/bin/env python3
"""Trajectory bench: run every program under every planner in a headless
LinuxCNC and check the sampled motion against the limits and the path.

    tests/trajectory-bench/run.py [-p tp0,tp1] [-g square,arcs] [-w workdir]

Run from a run-in-place tree, with scripts/rip-environment sourced."""
import argparse
import json
import random
import os
import subprocess
import sys

import analyze

HERE = os.path.dirname(os.path.abspath(__file__))

VMAX, AMAX, JMAX = 200.0, 2000.0, 50000.0
DT = 0.001  # servo period, -t

PLANNERS = {
    "tp0": {"PLANNER_TYPE": "0", "TRAJ_EXTRA": ""},
    "tp1": {"PLANNER_TYPE": "1", "TRAJ_EXTRA": ""},
    "sc": {"PLANNER_TYPE": "0", "TRAJ_EXTRA": "TPMOD = scurvemod"},
}

# a pass needs the limits kept within these margins, finite differences of
# sampled positions being what they are
TOL_V, TOL_A, TOL_J = 1.001, 1.01, 1.01


def programs():
    return sorted(f[:-4] for f in os.listdir(os.path.join(HERE, "programs"))
                  if f.endswith(".ngc") and os.path.exists(
                      os.path.join(HERE, "programs", f[:-4] + ".json")))


def run_one(planner, prog, work, override, events=""):
    d = os.path.join(work, "%s-%s-%g%s" % (planner, prog, override,
                                         "-ev" if events else ""))
    os.makedirs(d, exist_ok=True)
    # a position saved by an earlier run would start the machine there
    for f in ("position.txt", "sim.var", "sim.var.bak", "samples.txt"):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    with open(os.path.join(HERE, "bench.ini.in")) as f:
        ini = f.read()
    subst = {"BENCHDIR": HERE, "VMAX": "%g" % VMAX, "AMAX": "%g" % AMAX,
             "JMAX": "%g" % JMAX, "SERVO_PERIOD": "%d" % round(DT * 1e9)}
    subst.update(PLANNERS[planner])
    for k, v in subst.items():
        ini = ini.replace("@%s@" % k, v)
    with open(os.path.join(d, "bench.ini"), "w") as f:
        f.write(ini)
    open(os.path.join(d, "tool.tbl"), "w").close()
    out = os.path.join(d, "samples.txt")
    env = dict(os.environ)
    env["BENCH_NGC"] = os.path.join(HERE, "programs", prog + ".ngc")
    env["BENCH_OUT"] = out
    env["BENCH_OVERRIDE"] = "%g" % override
    env["BENCH_EVENTS"] = events
    with open(os.path.join(d, "log.txt"), "w") as log:
        rc = subprocess.call(["linuxcnc", "bench.ini"], cwd=d, env=env,
                             stdout=log, stderr=subprocess.STDOUT, timeout=4000)
    if rc != 0 or not os.path.exists(out):
        return {"error": "linuxcnc exit %d, see %s" % (rc, d)}
    try:
        return analyze.analyze(out, os.path.join(HERE, "programs", prog + ".json"),
                               DT, VMAX, AMAX, JMAX)
    except Exception as e:
        return {"error": "%s (%s)" % (e, d)}


def override_steps(spec, length=120.0):
    """feed override events: a new random override every period seconds,
    the same ones for every planner and program for a given seed"""
    f = spec.split(":")
    period, lo, hi = float(f[0]), float(f[1]), float(f[2])
    rng = random.Random(int(f[3]) if len(f) > 3 else 1)
    ev = []
    t = period
    while t < length:
        ev.append("%.3f:feed:%.3f" % (t, rng.uniform(lo, hi)))
        t += period
    return ",".join(ev)


def verdict(r):
    if "error" in r:
        return "ERROR"
    bad = []
    if r["v"] > TOL_V:
        bad.append("v")
    if r["a"] > TOL_A:
        bad.append("a")
    if r["j"] > TOL_J:
        bad.append("j")
    if r["dev"] > r["tol"] + 1e-4 and r["tol"] > 0:
        bad.append("dev")
    if r["end"] > 1e-4:
        bad.append("end")
    return "ok" if not bad else "FAIL " + ",".join(bad)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-p", "--planners", default="tp0,tp1")
    ap.add_argument("-g", "--programs", default="")
    ap.add_argument("-o", "--override", type=float, default=1.0)
    ap.add_argument("-w", "--work", default="/tmp/trajectory-bench")
    ap.add_argument("-j", "--json", default="")
    ap.add_argument("-s", "--steps", default="",
                    help="random feed override steps PERIOD:MIN:MAX[:SEED], "
                    "e.g. 0.25:0.2:1.8 for a new override every 0.25 s")
    ap.add_argument("-e", "--events", default="",
                    help='e.g. "0.5:pause,1.5:resume,2:feed:0.3,3:abort"')
    ap.add_argument("-t", "--period", type=float, default=1000,
                    help="servo period in microseconds, default 1000")
    a = ap.parse_args()
    global DT
    DT = a.period * 1e-6
    progs = a.programs.split(",") if a.programs else programs()
    if a.steps:
        a.events = ",".join(filter(None, [a.events, override_steps(a.steps)]))
    results = {}
    print("%-6s %-14s %8s %6s %6s %7s %6s %8s %8s  %s" % (
        "plan", "program", "time s", "v/V", "a/A", "j/J", "j99.9", "dev mm", "tol", "verdict"))
    for prog in progs:
        for p in a.planners.split(","):
            r = run_one(p, prog, a.work, a.override, a.events)
            if "abort" in a.events and ":run" not in a.events and "end" in r:
                r["end"] = 0.0  # stopped short on purpose
            results["%s/%s" % (p, prog)] = r
            if "error" in r:
                print("%-6s %-14s %s" % (p, prog, r["error"]))
                continue
            print("%-6s %-14s %8.3f %6.3f %6.3f %7.2f %6.2f %8.4f %8.4f  %s" % (
                p, prog, r["time"], r["v"], r["a"], r["j"], r["j999"], r["dev"],
                r["tol"], verdict(r)), flush=True)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(results, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
