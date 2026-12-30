"""Intersection traces on the physical A5-04 lower face (SI)."""

import json
from types import SimpleNamespace

import numpy as np
from geometry import HALF, NODES, SCALE, B, K, face, generators, mv, normal, tr
from motion import closed
from scipy.linalg import expm
from scipy.optimize import brentq

REAR = K - 13 / 120
G = 1 + REAR**2
RADIUS = 0.0004 * np.sqrt(G)
STEP = 0.075
TOL = 1e-12
MIXED = np.ones(3)
ZERO = np.zeros(3)


def invert(x, y):
    # Rib: solve for the midsurface chart from the two physical coordinates.
    u, v = x, y
    for _ in range(10):
        a = u - K * v
        p = (0.4 - v / 6 - 2 * a) / 5
        q = 0.04 - K * p - a / 30
        h = HALF / np.sqrt(1 + p * p + q * q)
        u, v = x - h * p, y - h * q
    a = u - K * v
    return np.column_stack((x, y, 0.04 * v + a * (0.4 - v / 6 - a) / 5 - h)), a, v


def along(v, r):
    # Rear web: fixed material station and signed horizontal offset.
    base = 0.65 * (0.4 - v / 6) + r
    a = base
    for _ in range(8):
        nx, ny, _ = normal(a, v).T
        a = base + HALF * (nx - REAR * ny)
    center = np.column_stack((a + K * v, v, 0.04 * v + 0.2 * a * (0.4 - v / 6 - a)))
    return center - HALF * normal(a, v), a


def rear_station(station, r):
    v = station - REAR * r / G
    for _ in range(8):
        s, a = along(v, r)
        v = v + (station - (s[:, 1] + REAR * r / G))
    return s, a, v


def pg(a, v):
    z = 0.1 * v * np.maximum(a - 0.5 * (0.4 - v / 6), 0.0)
    return z[:, None] * np.array([0.0, 0.0, 1.0])


def chain(row, t, q):
    grid = SimpleNamespace(row=row, t=t)
    return closed(grid, q)[0]


def matrix(row, t, q):
    logs = generators(q, 1)
    nodes = [NODES[0]]
    for gen in logs:
        nodes.append(nodes[-1] @ expm(gen))
    return np.stack([nodes[i] @ expm(logs[i] * u) for i, u in zip(row, t, strict=True)])


def move(p, v, method=chain, q=MIXED, segment=None):
    row = np.floor(v / STEP).astype(int) if segment is None else np.full(len(v), segment)
    t = v / STEP - row
    a, b = (method(row, t, d) for d in (ZERO, q))
    return b[:, :3, 3] + mv(b[:, :3, :3] @ tr(a[:, :3, :3]), p - a[:, :3, 3])


def error(a, b):
    return float(np.max(np.linalg.norm(a - b, axis=1)))


def intersections():
    reference, current, wrong, split_shift = [], [], [], []
    for i in (4, 8, 12):
        mid = i * STEP
        for sign in (-1, 1):
            w = -sign * 0.002
            split = face(np.array([mid]), np.array([w]))[0][0, 1]
            split_shift.append(float(split - mid))
            assert mid - 0.0004 < split < mid + 0.0004
            mid_v = invert(0.1 + B * mid - w * SCALE, mid)[2]
            for row, lo, hi in ((i - 1, mid - 0.0004, split), (i, split, mid + 0.0004)):
                y = np.linspace(lo, hi, 5)
                s, a, v = invert(0.1 + B * y - w * SCALE, y)
                assert np.all((row * STEP - TOL <= v) & (v <= (row + 1) * STEP + TOL))
                assert np.all(pg(a, v) == 0.0)
                skin = face(v, np.full_like(v, w))[0]
                # Use the common node exactly on each adjacent element.
                v_skin = np.where(y == split, mid, v)
                target = move(skin, v_skin, segment=row)
                reference.append(error(s, skin))
                current.append(error(move(s, v, matrix), target))
                wrong.append(error(move(s, np.full_like(v, mid_v), matrix), target))
            y = np.linspace(mid - 0.0004, mid + 0.0004, 9)
            r = sign * RADIUS
            s, a, v = invert(0.26 + REAR * y + r, y)
            web, u, h = rear_station(y + REAR * r / G, r)
            reference.append(error(s, web))
            current.append(error(move(s, v, matrix) + pg(a, v), move(web, h) + pg(u, h)))
    assert max(reference + current) <= TOL and min(wrong) > TOL
    return {
        "max_reference": max(reference),
        "max_current": max(current),
        "wrong_per_half_min": min(wrong),
        "wrong_per_half_max": max(wrong),
        "split_offsets": split_shift,
    }


def start(r):
    return along(np.zeros(1), r)[0][0, 1] + REAR * r / G


def root():
    cross = brentq(start, -RADIUS, RADIUS, xtol=1e-19)
    values = {"cross": cross}
    for part, r in (
        ("original", np.linspace(-RADIUS, cross, 17)),
        ("trim", np.linspace(cross, RADIUS, 17)),
    ):
        if part == "original":
            s, a, v = invert(0.26 + r / G, -REAR * r / G)
            other = rear_station(np.zeros_like(r), r)[0]
        else:
            v = np.zeros_like(r)
            s, a = along(v, r)
            other = invert(s[:, 0], s[:, 1])[0]
        out = {"chart_error": error(s, other), "max_v": float(max(v)), "pg": error(pg(a, v), 0)}
        assert out["chart_error"] < TOL and min(v) >= -TOL and max(v) < STEP
        for name, q in (("twist", np.array([1.0, 0.0, 0.0])), ("bend", np.array([0.0, 1.0, 0.0]))):
            current = move(s, v, q=q, segment=0)
            assert error(current, move(s, v, matrix, q, segment=0)) <= TOL
            out[name] = error(current, s)
        for name in ("pg", "twist", "bend"):
            assert (out[name] > TOL) == (part == "original")
        values[part] = out
    return values


if __name__ == "__main__":
    print(json.dumps({"intersections": intersections(), "root": root()}, indent=2, allow_nan=False))
