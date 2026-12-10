#!/usr/bin/env python3
"""Write the bench programs and, for each, the programmed path it must
follow: programs/NAME.ngc and programs/NAME.json, the json holding the path
as a dense polyline in mm and the blend tolerance in force."""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "programs")


class Prog:
    def __init__(self, name, tol):
        self.name = name
        self.tol = tol
        self.lines = ["G21 G90 G17 G40 G49 G94", "G64 P%g" % tol if tol > 0 else "G61"]
        self.pos = (0.0, 0.0, 0.0)
        self.path = [list(self.pos)]
        self.lines.append("G0 X0 Y0 Z0")

    def raw(self, s):
        self.lines.append(s)

    def line(self, x=None, y=None, z=None, f=None, rapid=False):
        x = self.pos[0] if x is None else x
        y = self.pos[1] if y is None else y
        z = self.pos[2] if z is None else z
        word = "G0" if rapid else "G1"
        s = "%s X%.6f Y%.6f Z%.6f" % (word, x, y, z)
        if f is not None and not rapid:
            s += " F%g" % f
        self.lines.append(s)
        self.pos = (x, y, z)
        self.path.append([x, y, z])

    def arc(self, x, y, cx, cy, cw, z=None, f=None, turns=0):
        """XY arc to (x, y) around (cx, cy), helical when z is given."""
        x0, y0, z0 = self.pos
        z = z0 if z is None else z
        a0 = math.atan2(y0 - cy, x0 - cx)
        a1 = math.atan2(y - cy, x - cx)
        r = math.hypot(x0 - cx, y0 - cy)
        if cw:
            sweep = a1 - a0
            while sweep >= -1e-12:
                sweep -= 2 * math.pi
        else:
            sweep = a1 - a0
            while sweep <= 1e-12:
                sweep += 2 * math.pi
        sweep += (-1 if cw else 1) * 2 * math.pi * turns
        s = "%s X%.6f Y%.6f Z%.6f I%.6f J%.6f" % ("G2" if cw else "G3", x, y, z, cx - x0, cy - y0)
        if turns:
            s += " P%d" % (turns + 1)
        if f is not None:
            s += " F%g" % f
        self.lines.append(s)
        n = max(8, int(abs(sweep) * r / 0.01))
        for k in range(1, n + 1):
            t = k / n
            a = a0 + sweep * t
            self.path.append([cx + r * math.cos(a), cy + r * math.sin(a), z0 + (z - z0) * t])
        self.pos = (x, y, z)

    def write(self):
        self.lines.append("M2")
        with open(os.path.join(OUT, self.name + ".ngc"), "w") as f:
            f.write("\n".join(self.lines) + "\n")
        with open(os.path.join(OUT, self.name + ".json"), "w") as f:
            json.dump({"tol": self.tol, "path": self.path}, f)


def square():
    p = Prog("square", 0.05)
    p.line(50, 0, f=6000)
    p.line(50, 50)
    p.line(0, 50)
    p.line(0, 0)
    p.write()


def long_line():
    p = Prog("long_line", 0.05)
    p.line(400, 0, f=12000)
    p.line(0, 0)
    p.write()


def zigzag():
    p = Prog("zigzag", 0.05)
    for k in range(20):
        p.line(5 * (k + 1), 5 if k % 2 == 0 else 0, f=6000)
    for k in range(20):
        p.line(100 + 3 * (k + 1), 1.5 * (k % 2), f=6000)
    p.write()


def chords(name, r, chord, f, tol, turns=1.0):
    p = Prog(name, tol)
    p.line(r, 0, f=f)
    n = int(round(2 * math.pi * r * turns / chord))
    for k in range(1, n + 1):
        a = 2 * math.pi * turns * k / n
        p.line(r * math.cos(a), r * math.sin(a))
    p.write()


def fine_spiral():
    """Dense CAM-like output: an Archimedean spiral in 0.02 mm chords."""
    p = Prog("fine_spiral", 0.005)
    p.line(2, 0, f=3000)
    a, r = 0.0, 2.0
    while r < 12.0:
        a += 0.02 / r
        r = 2.0 + 10.0 * a / (6 * math.pi)
        p.line(r * math.cos(a), r * math.sin(a))
    p.write()


def arcs():
    p = Prog("arcs", 0.05)
    p.line(20, 0, f=6000)
    p.arc(30, 10, 20, 10, cw=False)          # tangent line to arc
    p.line(30, 30)
    p.arc(40, 40, 40, 30, cw=True)
    p.arc(50, 50, 40, 50, cw=False)          # S bend, curvature flips
    p.line(80, 50)
    p.arc(80, 50, 80, 45, cw=True)           # full circle r 5
    p.line(100, 50)
    p.write()


def helix():
    p = Prog("helix", 0.05)
    p.line(10, 0, f=3000)
    p.arc(10, 0, 0, 0, cw=False, z=-10, turns=3)
    p.line(0, 0, -10)
    p.write()


def exact_stop():
    p = Prog("exact_stop", 0.0)
    for k in range(10):
        p.line(k + 1, (k % 2) * 1.0, f=6000)
    p.write()


def rapids():
    p = Prog("rapids", 0.1)
    p.line(100, 0, rapid=True)
    p.line(100, 100, rapid=True)
    p.line(0, 100, -20, rapid=True)
    p.line(0, 0, 0, rapid=True)
    p.write()


def feed_per_rev():
    # 20 rev/s at 2 mm/rev: 40 mm/s, through the spindle speed feedback
    p = Prog("feed_per_rev", 0.05)
    p.raw("M3 S1200")
    p.raw("G95 F2")
    p.line(30, 0)
    p.line(30, 30)
    p.arc(0, 30, 15, 30, False)
    p.line(0, 0)
    p.raw("G94 M5")
    p.write()


def from_ngc(name, tol):
    """The path of a program kept as written, not generated: G0 and G1
    with X, Y and Z words in absolute mm, which is all these hold."""
    pos = [0.0, 0.0, 0.0]
    path = [list(pos)]
    with open(os.path.join(OUT, name + ".ngc")) as f:
        for line in f:
            w = line.split("(")[0].upper().split()
            if not w or w[0] not in ("G0", "G1"):
                continue
            for word in w[1:]:
                if word[0] in "XYZ":
                    pos["XYZ".index(word[0])] = float(word[1:])
            if path[-1] != pos:
                path.append(list(pos))
    with open(os.path.join(OUT, name + ".json"), "w") as f:
        json.dump({"tol": tol, "path": path}, f)


def main():
    os.makedirs(OUT, exist_ok=True)
    square()
    long_line()
    zigzag()
    chords("circle_chords", 20.0, 0.2, 6000, 0.01)
    fine_spiral()
    arcs()
    helix()
    exact_stop()
    rapids()
    feed_per_rev()
    # trochoidal clearing as a CAM writes it: 17900 lines of 0.5-1 mm
    from_ngc("adaptive", 0.05)
    # tpnext's planner load test: 800 lines in a 0.022 mm zigzag
    from_ngc("tpnext_planner_load", 0.05)


if __name__ == "__main__":
    sys.exit(main())
