#!/usr/bin/env python3
"""Check a sampled run against the axis limits and the programmed path.

Samples are halsampler lines of X Y Z in micrometres and the motion
current velocity, one per servo cycle. Velocity, acceleration and jerk per
axis come from backward differences of the positions."""
import json
import math
import sys

import numpy as np
from scipy.spatial import cKDTree


def load_samples(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("overrun"):
                raise RuntimeError("sampler overrun in " + path)
            parts = line.split()
            if len(parts) >= 3:
                rows.append([float(v) for v in parts[:3]])
    return np.array(rows) / 1000.0


def path_deviation(pos, ref, near=0.0):
    """Largest distance from a sample to the programmed polyline, walking
    along the polyline as the samples move along it. A sample further
    than near from the segments about the walk is looked up along the
    whole polyline, and the walk goes on from there: on a path that
    passes the same place again the walk can take a later pass and lose
    the one the samples are on."""
    a = ref[:-1]
    b = ref[1:]
    ab = b - a
    ab2 = np.maximum((ab * ab).sum(axis=1), 1e-30)
    worst = 0.0
    worst_at = 0
    i = 0
    n = len(a)
    for k, p in enumerate(pos):
        lo = max(0, i - 50)
        hi = min(n, i + 2000)
        ap = p - a[lo:hi]
        t = np.clip((ap * ab[lo:hi]).sum(axis=1) / ab2[lo:hi], 0.0, 1.0)
        d = ap - t[:, None] * ab[lo:hi]
        d2 = (d * d).sum(axis=1)
        m = int(np.argmin(d2))
        i = lo + m
        dist = math.sqrt(d2[m])
        if dist > near:
            ap = p - a
            t = np.clip((ap * ab).sum(axis=1) / ab2, 0.0, 1.0)
            d = ap - t[:, None] * ab
            d2 = (d * d).sum(axis=1)
            m = int(np.argmin(d2))
            if d2[m] < dist * dist:
                i = m
                dist = math.sqrt(d2[m])
        if dist > worst:
            worst = dist
            worst_at = k
    return worst, worst_at


def path_reach(pos, ref):
    """Largest distance from a point of the programmed polyline to the
    path the samples trace: the other half of the deviation, which
    catches a blend that turns short of a corner. Every sampled segment
    is searched, since a path may pass the same place more than once:
    those near the point, as a segment within d of it has an end within
    d plus half the longest segment."""
    a = pos[:-1]
    ab = pos[1:] - a
    ab2 = np.maximum((ab * ab).sum(axis=1), 1e-30)
    half = 0.5 * math.sqrt(float(ab2.max())) + 1e-9
    tree = cKDTree(pos)
    dn, _ = tree.query(ref)
    worst = 0.0
    for p, r in zip(ref, dn):
        near = np.array(tree.query_ball_point(p, r + half), dtype=int)
        k = np.unique(np.concatenate((near, near - 1)))
        k = k[(k >= 0) & (k < len(a))]
        ap = p - a[k]
        t = np.clip((ap * ab[k]).sum(axis=1) / ab2[k], 0.0, 1.0)
        d = ap - t[:, None] * ab[k]
        worst = max(worst, math.sqrt(float((d * d).sum(axis=1).min())))
    return worst


def analyze(samples, refjson, dt, vmax, amax, jmax):
    pos = load_samples(samples)
    with open(refjson) as f:
        ref = json.load(f)
    refp = np.array(ref["path"])
    # the moving part, with a few still cycles either side
    step = np.abs(np.diff(pos, axis=0)).max(axis=1)
    moving = np.nonzero(step > 1e-9)[0]
    if len(moving) == 0:
        raise RuntimeError("no motion in " + samples)
    first, last = moving[0], moving[-1] + 1
    seg = pos[max(0, first - 3): last + 4]
    v = np.diff(seg, axis=0) / dt
    a = np.diff(v, axis=0) / dt
    j = np.diff(a, axis=0) / dt
    dev, dev_at = path_deviation(seg[::1], refp, 0.5 * ref["tol"])
    reach = path_reach(seg, refp)
    end_err = float(np.abs(pos[-1] - refp[-1]).max())
    vtan = np.sqrt((v * v).sum(axis=1))
    return {
        "time": (last - first) * dt,
        "v": float(np.abs(v).max() / vmax),
        "a": float(np.abs(a).max() / amax),
        "j": float(np.abs(j).max() / jmax),
        # one cycle spikes aside: the 99.9th percentile of the jerk
        "j999": float(np.percentile(np.abs(j).max(axis=1), 99.9) / jmax),
        "vtan": float(vtan.max()),
        "dev": max(dev, reach),
        "reach": reach,
        "tol": ref["tol"],
        "end": end_err,
    }


def main():
    if len(sys.argv) != 7:
        print("usage: analyze.py samples ref.json dt vmax amax jmax", file=sys.stderr)
        return 2
    r = analyze(sys.argv[1], sys.argv[2], *[float(x) for x in sys.argv[3:]])
    print(json.dumps(r, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
