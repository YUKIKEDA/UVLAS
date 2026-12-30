"""A5-04 local lift experiment. Outputs diagnostic records even on a failed criterion."""

import json
from itertools import pairwise

import numpy as np
from geometry import A, D, E, boundary, grid, initialize, mv
from mechanics import FREE, analytic, independent, integrate
from motion import closed, prepare, response


def points():
    row = np.repeat(np.arange(16), 3)
    t = np.tile([0.0, 0.5, 1.0], 16)
    w = np.column_stack(
        [np.tile(np.arange(-3, 4) * 0.002, (len(t), 1)), boundary(0.075 * (row + t))]
    )
    return prepare(initialize(row.repeat(8), t.repeat(8), w.ravel()))


def check_edges(g, q):
    x, v, b, j = response(g, q)
    pose, _ = closed(g, q)
    reset, _ = closed(g, q, True)

    def world(p, eta):
        return p[:, :3, 3] + mv(p[:, :3, :3], eta)

    current = world(pose, g.eta)
    nominal = np.stack([g.w * 0, g.w, g.w * 0 + 0.0125], axis=1)
    face = abs(g.w) <= 0.002
    top = np.max(abs((g.p + x[:, :, 0] - current)[face]))
    offset = np.max(abs((world(pose, nominal) - current)[face]))

    def jump(values):
        a = values.reshape(16, 3, 8, 3)
        return np.max(abs(a[:-1, -1] - a[1:, 0]))

    broken = jump(world(reset, g.eta))
    checks = {"contact": top, "position": 0.0, "speed": 0.0, "acceleration": 0.0}
    for d in np.linspace(0, 0.001, 9):
        p = g.p + d * g.n + x[:, :, 0] + d * 0.001 * q[2] * E[2]
        speed = v[:, :, 0] + d * (FREE @ D)
        acc = b[:, :, 0] + mv(j + d * FREE, A)
        for key, arr in (("position", p), ("speed", speed), ("acceleration", acc)):
            checks[key] = max(checks[key], jump(arr))
    return checks, offset, broken


def maxabs(x):
    return float(np.max(abs(x)))


def compare(actual, reference, rel=1e-5, tol=1e-10):
    return {
        k: maxabs(v - reference[k]) / (tol + rel * maxabs(reference[k])) for k, v in actual.items()
    }


def check(grids, state):
    low, high, edges = grids
    q = np.array(state, dtype=float)
    actual, quality, wrong = analytic(high, q)
    coarse, coarse_quality, _ = analytic(low, q)
    checks, offset, broken = check_edges(edges, q)
    quadrature = compare(coarse, actual, 1e-7, 1e-12)
    refs = [independent(high, q, h) for h in (0.02, 0.01, 0.005)]
    differences = [
        compare(actual, {k: (16 * b[k] - a[k]) / 15 for k in a}) for a, b in pairwise(refs)
    ]
    controls = compare(wrong, actual)
    controls.update(arm=offset / 1e-11, reset=broken / 1e-11)
    ok = all(
        min(d["det"], d["minimum"]) > 0 and max(d["symmetry"], d["rigid"]) <= 1e-11
        for d in (quality, coarse_quality)
    )
    ok = (
        ok
        and max(checks.values()) <= 1e-11
        and max(quadrature.values()) <= 1
        and all(max(r.values()) <= 1 for r in differences)
    )
    ok = ok and (not q[2] or min(controls.values()) > 1)
    return {
        "state": state,
        "values": {k: np.asarray(v).tolist() for k, v in actual.items()},
        "quality": quality,
        "coarse": coarse_quality,
        "edges": checks,
        "negative": controls,
        "quadrature": quadrature,
        "reference": differences,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    inputs = integrate(prepare(grid(8, 2))), integrate(prepare(grid(12, 3))), points()
    records = [check(inputs, q) for q in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)]]
    print(json.dumps(records, allow_nan=False, indent=2))
    raise SystemExit(not all(r["passed"] for r in records))
