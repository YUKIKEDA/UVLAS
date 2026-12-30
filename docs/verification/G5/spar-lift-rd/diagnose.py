"""Independent time trajectory, polarization, and gradient truncation check."""

import itertools
import json

import numpy as np
from lift import LOAD, RHO, A, D, E, H, compare, compute, direct, reference, rule, run


def trajectory(grid, q, h):
    s, w, area, z, dz = grid
    volume = RHO * area[:, None] * dz
    traction = (abs(w) <= 0.002) * area
    rot = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
    shift = np.array([0.2, -0.1, 0.4])
    face = np.column_stack((s, w, s * 0 + H))
    u = np.minimum(1, (0.006 - abs(w)) / 0.004)[:, None]
    chi = u**3 * (10 - 15 * u + 6 * u * u)

    def position(state):
        top = direct(s, w, state)[0]
        base = (1 - chi) * face + chi * top
        x = base[:, None] + z[None, :, None] * (1 + state[2]) * E[2]
        return x, traction @ (top @ LOAD), traction @ ((top @ rot.T + shift) @ (rot @ LOAD))

    def first(y):
        return (8 * (y[3] - y[1]) - (y[4] - y[0])) / (12 * h)

    times = np.arange(-2, 3) * h
    x, work, turned = zip(*(position(q + t * D + 0.5 * t * t * A) for t in times), strict=True)
    v = first(x)
    a = (16 * ((x[1] - x[2]) + (x[3] - x[2])) - ((x[0] - x[2]) + (x[4] - x[2]))) / (12 * h * h)

    def norm(y):
        return np.sum(volume * np.sum(y * y, axis=-1))

    def kinetic(d):
        return norm(first([position(q + t * d)[0] for t in times])) / 2

    matrix = np.array([[kinetic(i + j) - kinetic(i) - kinetic(j) for i in E] for j in E])
    return {
        "mass": matrix,
        "inertia": np.sum(volume * np.sum(v * a, axis=-1)),
        "kinetic": norm(v) / 2,
        "work": first(work),
        "turned_work": first(turned),
        "turned_kinetic": norm(first([row @ rot.T + shift for row in x])) / 2,
    }


def check(state):
    q = np.array(state, dtype=float)
    grid = rule(16)
    rows = run(q)
    expected = compute(grid, q)[0]
    expected.update(turned_work=expected["work"], turned_kinetic=expected["kinetic"])
    refs = []
    for h in (0.002, 0.001, 0.0005):
        refs.append(reference(grid, q, h) | trajectory(grid, q, h))
    errors = []
    gradients = []
    for a, b in itertools.pairwise(refs):
        richardson = {k: (16 * b[k] - a[k]) / 15 for k in b}
        gradients.append(richardson["gradient"])
        errors.append(compare(expected, richardson))
    ok = all(max(err.values()) <= 1 for err in errors)
    if not q.any():
        ok = ok and max(abs(v) for v in [*gradients, expected["gradient"]]) <= 1e-11
    ok = ok and max(rows["errors"].values()) <= 1e-12 and rows["minimum"] > 0 and rows["det"] > 0
    ok = ok and max(rows["quadrature"].values()) <= 1 and (not q.any() or rows["outside"] > 1e-12)
    ok = ok and (not q[2] or min(rows["negative"]) > 1)
    return {
        "state": state,
        "raw_gradients": [r["gradient"] for r in refs],
        "extrapolated": gradients,
        "errors": errors,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    data = [check(q) for q in [(0, 0, 0), (0.06, 0, 0), (0, 0.04, 0), (0.06, 0.04, 0.002)]]
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(not all(d["passed"] for d in data))
