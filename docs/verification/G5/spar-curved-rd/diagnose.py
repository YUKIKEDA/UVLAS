"""Isolate lateral quadrature and reference cancellation with v1 held fixed."""

import json
from itertools import pairwise
from unittest.mock import patch

import experiment
import mechanics
import numpy as np
from experiment import check_edges, compare, maxabs, points
from geometry import D, E, boundary, grid, initialize
from mechanics import analytic, independent, integrate
from motion import apply, jets, prepare
from numpy.polynomial.legendre import leggauss


def stable(g, q):
    pose, dp = jets(g, q, D)
    ref, rp = jets(g, np.zeros(3), D)
    x = apply(g, pose[0] - ref[0], dp[0] - rp[0], 0)
    v, a = (apply(g, pose[i], dp[i], 0) for i in (1, 2))
    modes = []
    for d in E:
        p, r = jets(g, q, d)
        modes.append(apply(g, p[1], r[1], 0)[:, :, 0])
    return x, v, a, np.stack(modes, axis=-1)


def lateral():
    # Keep v1's two-point layer rule and eight-point span integration.
    x, wt = leggauss(8)
    y, wy = leggauss(12)
    j, t, k, lane = np.indices((16, 8, 4, 12)).reshape(4, -1)
    u = (x[t] + 1) / 2
    split = boundary(0.075 * (j + u))
    cuts = np.stack(
        [0 * split - 0.006, 0 * split - 0.002, split, 0 * split + 0.002, 0 * split + 0.006]
    )
    m = np.arange(len(j))
    left, right = cuts[k, m], cuts[k + 1, m]
    g = initialize(j, u, left + (right - left) * (y[lane] + 1) / 2)
    g.area = (right - left) * wt[t] * wy[lane] / 4
    g.contact = g.area * (abs(g.w) <= 0.002) * np.linalg.norm(np.cross(g.pt, g.pw), axis=1)
    g.depth = []
    z, dz = leggauss(2)
    for layer, degrees in enumerate([0, 45, -45, 90, 90, -45, 45, 0]):
        angle = np.deg2rad(degrees)
        c, s = np.cos(angle), np.sin(angle)
        axes = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for sample, weight in zip(z, dz, strict=True):
            g.depth.append(((layer + (1 + sample) / 2) * 0.000125, weight * 0.0000625, axes))
    return g


def strict(x, y, quad=False):
    rel = 1e-7 if quad else 1e-5
    errors = compare(x, y, rel, 1e-12 if quad else 1e-10)
    for k in ("kinetic", "inertia"):
        if k in x:
            errors[k] = maxabs(x[k] - y[k]) / (1e-20 + rel * abs(y[k]))
    if "mass" in x:
        s = np.sqrt(np.diag(y["mass"]))
        errors["mass"] = maxabs((x["mass"] - y["mass"]) / (1e-20 + rel * np.outer(s, s)))
    return errors


def evaluate(grids, edge, state):
    q = np.array(state, dtype=float)
    rows = [analytic(g, q) for g in grids]
    high, _, wrong = rows[-1]
    checks, offset, broken = check_edges(edge, q)
    ratios = [strict(r[0], high, True) for r in rows[:-1]]
    refs = [independent(grids[-1], q, h) for h in (0.02, 0.01, 0.005)]
    tests = [strict(high, {k: (16 * b[k] - a[k]) / 15 for k in a}) for a, b in pairwise(refs)]
    negative = strict(wrong, high)
    negative.update(arm=offset / 1e-11, reset=broken / 1e-11)
    quality = [d for _, d, _ in rows]
    ok = all(
        min(d["det"], d["minimum"]) > 0 and max(d["symmetry"], d["rigid"]) <= 1e-11 for d in quality
    )
    ok = ok and max(checks.values()) <= 1e-11 and max(ratios[-1].values()) <= 1
    ok = ok and all(max(test.values()) <= 1 for test in tests)
    ok = ok and (not q[2] or min(negative.values()) > 1)
    if not q.any():
        ok = ok and all(abs(r[0]["gradient"]) <= 1e-12 for r in rows)
    if q[1]:
        ok = ok and all(ratios[0][k] > 1 >= ratios[1][k] for k in ("energy", "gradient", "tangent"))
    return {
        "state": state,
        "values": {k: np.asarray(v).tolist() for k, v in high.items()},
        "quality": quality,
        "edges": checks,
        "negative": negative,
        "quadrature": ratios,
        "reference": tests,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    # Replace only the primary variation evaluation, not the independent reference.
    with patch.object(mechanics, "response", stable), patch.object(experiment, "response", stable):
        gs = [integrate(prepare(g)) for g in [grid(8, 2), lateral(), grid(12, 3), grid(16, 4)]]
        records = [evaluate(gs, points(), q) for q in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)]]
    print(json.dumps(records, allow_nan=False, indent=2))
    raise SystemExit(not all(r["passed"] for r in records))
