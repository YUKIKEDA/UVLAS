"""Initial rate for two translating wings with prescribed wake convection."""

import json
import runpy
import sys
from pathlib import Path

import numpy as np

base = Path(sys.argv[1]) / "docs/verification/IM-03"
ref = runpy.run_path(str(base / "vmulti-harmonic-v1/reference.py"))
grids, p, n, _, _ = ref["received_context"](0, 2, 8)


def dot(a, b):
    return np.sum(a * b, axis=-1)


def segment(q, start, end):
    left = q[:, None, :] - start
    right = q[:, None, :] - end
    a = np.sqrt(dot(left, left) + 1e-10)
    b = np.sqrt(dot(right, right) + 1e-10)
    factor = (1 / a + 1 / b) / (4 * np.pi * (a * b + dot(left, right) + 1e-10))
    return np.cross(end - start, left) * factor[:, :, None]


def panels(q, quads):
    return sum(segment(q, quads[:, i], quads[:, (i + 1) % 4]) for i in range(4))


def flatten(items):
    return np.concatenate([ref["quads"](wing) for wing in items])


def moved(t):
    grids1 = [grids[0] + [0.0, 0.0, t / 16], grids[1]]
    q = p.astype(np.result_type(t, float))
    q[:16, 2] += t / 16
    rear = [g[-1] + [20 * t, 0.0, 0.0] for g in grids]
    wake = flatten(
        [np.stack([g[-1], end]) for g, end in zip(grids1, rear, strict=True)]
    )
    return q, flatten(grids1), wake


def matrices(t):
    q, bound, wake = moved(t)
    return tuple(dot(panels(q, quads), n[:, None, :]) for quads in [bound, wake])


step = 1e-20
a, w = matrices(1j * step)
rhs = np.r_[np.full(16, 1 / 16), np.zeros(16)]
te = np.r_[8:16, 24:32]
gamma = np.linalg.solve(a.real, rhs)
motion = a.imag / step @ gamma
birth = w.imag / step @ gamma[te]
rate = np.linalg.solve(a.real, -motion - birth)

# One retained row. The old endpoint starts at the previous rear edge.
h = 1 / 64


def wake_operator(points, wake, order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    downstream = np.zeros((len(points), len(wake), 3))
    for x, weight in zip(nodes, weights, strict=True):
        suffix = wake.copy()
        suffix[:, :2] += (x + 1) / 2 * (wake[:, 3:1:-1] - wake[:, :2])
        downstream += weight / 2 * panels(points, suffix)
    return panels(points, wake) - downstream, downstream


def solve(j, old, past, order):
    q, bound, wake = moved(h)
    shift = (j - 1) * h / 16
    q[:16, 2] += shift
    bound[:16, :, 2] += shift
    wake[:8, :, 2] += shift
    front, rear = wake_operator(q, wake, order)
    matrix = panels(q, bound)
    matrix[:, te] += front
    g = np.linalg.solve(dot(matrix, n[:, None]), rhs - dot(rear, n[:, None]) @ old[te])
    delta = h * rate if j == 1 else old - past
    derivative = (3 * (g - old) - delta) / (2 * h)
    moved_grids = [grids[0] + [0, 0, j * h / 16], grids[1]]

    def xyz(v):
        wing, chord, span = v
        return moved_grids[wing][chord, span]

    strength = {}
    for row, value in enumerate(g):
        wing, cell = divmod(row, 16)
        chord, span = divmod(cell, 8)
        corners = [
            (wing, chord + i, span + k) for i, k in [(0, 0), (0, 1), (1, 1), (1, 0)]
        ]
        for u, v in zip(corners, corners[1:] + corners[:1], strict=True):
            pair = (min(u, v), max(u, v))
            strength[pair] = strength.get(pair, 0) + (value if u < v else -value)
    pairs = [p for p in strength if p[0][1] != 2 or p[1][1] != 2]
    ends = np.array([[xyz(x), xyz(y)] for x, y in pairs])
    centers = ends.mean(axis=1)
    front, rear = wake_operator(centers, wake, order)
    v = np.sum(front * g[te, None] + rear * old[te, None], axis=1)
    v += np.array([[20, 0, 0 if x[0] else -1 / 16] for x, _ in pairs])
    for pair, val in strength.items():
        u, w = map(xyz, pair)
        induced = segment(centers, u[None], w[None])[:, 0]
        if pair in pairs:
            induced[pairs.index(pair)] = 0
        v += induced * val
    forces = np.array([strength[pair] for pair in pairs])[:, None] * np.cross(
        v, ends[:, 1] - ends[:, 0]
    )
    loads = np.zeros((2, 2, 3))

    def record(wing, x, f):
        loads[wing, 0] += 1.2 * f
        loads[wing, 1] += 1.2 * np.cross(x, f)

    for pair, x, f in zip(pairs, centers, forces, strict=True):
        record(pair[0][0], x, f)
    for i, quad in enumerate(bound):
        for ids in ([0, 2, 1], [0, 3, 2]):
            x, y, z = quad[ids]
            record(i // 16, (x + y + z) / 3, derivative[i] * np.cross(y - x, z - x) / 2)
    return g, derivative, loads


def march(order):
    first = solve(1, gamma, None, order)
    second = solve(2, first[0], gamma, order)
    return first, second


small = march(24)
large = march(48)
for x, y in zip(small, large, strict=True):
    for a, b in zip(x, y, strict=True):
        assert np.max(abs(a - b)) < 1e-12
# Mutants retain the same solved Gamma and change only the BDF term.
(first, d1, _), (second, d2, _) = large
omitted_rate = 3 * (first - gamma) / (2 * h)
repeated_rate = (3 * (second - first) - h * rate) / (2 * h)
assert np.max(abs(omitted_rate - d1)) > 2
assert np.max(abs(repeated_rate - d2)) > 1
print(
    json.dumps(
        [
            {"gamma": g.tolist(), "rate": d.tolist(), "loads": f.tolist()}
            for g, d, f in large
        ],
        indent=2,
    )
)
