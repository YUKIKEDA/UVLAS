"""A first-span test of the beam lifting field with both web ends fixed."""

import json

import numpy as np
from edge import (
    MIXED,
    RADIUS,
    REAR,
    STEP,
    TOL,
    ZERO,
    G,
    along,
    chain,
    error,
    invert,
    matrix,
    move,
    start,
)
from geometry import ROT, SCALE, SHIFT, B, E, K, face, mv, normal, tr
from scipy.optimize import brentq


def weight(s, v):
    x, y = s[:, :2].T
    left = 0.1 + B * y + 0.002 * SCALE
    right = 0.26 + REAR * y - RADIUS
    xi = np.clip((x - left) / (right - left), 0.0, 1.0)
    station = y + REAR * (x - 0.26 - REAR * y) / G
    d = np.maximum(STEP - v, 0.0)
    factor = np.divide(d * d, d * d + station * station, out=np.zeros_like(d), where=v < STEP)
    return (xi**2 * (3 - 2 * xi) * factor)[:, None]


def lift(s, v, p, q=ZERO, *, shift=ZERO, rot=E):
    # Apply a common spatial transform directly to the beam poses.
    row = np.zeros(len(v), dtype=int)
    base = chain(row, v / STEP, ZERO)
    current = chain(row, v / STEP, q)
    arm = mv(tr(base[:, :3, :3]), p - base[:, :3, 3])
    beam = mv(rot @ current[:, :3, :3], arm) + current[:, :3, 3] @ rot.T + shift
    root = p @ rot.T + shift
    return beam + weight(s, v) * (root - beam)


def groups():
    cross = brentq(start, -RADIUS, RADIUS, xtol=1e-19)
    r = np.linspace(-RADIUS, cross, 17)
    s, _, v = invert(0.26 + r / G, -REAR * r / G)
    yield "original", s, v, s
    v = np.zeros(17)
    yield "trim", along(v, np.linspace(cross, RADIUS, 17))[0], v, None
    v = np.repeat(np.linspace(0.0, STEP, 17), 3)
    yield "bond", face(v, np.tile([-0.002, 0.0, 0.002], 17))[0], v, None
    for name, vs in (
        ("interface", [STEP]),
        ("root", [0.0]),
        ("interior", np.linspace(0.0, STEP, 9)),
    ):
        v = np.repeat(vs, 17 * 3)
        a = np.tile(np.repeat(np.linspace(0.0, 1.0, 17), 3), len(vs)) * (0.4 - v / 6)
        n = normal(a, v)
        c = np.column_stack((a + K * v, v, 0.04 * v + 0.2 * a * (0.4 - v / 6 - a)))
        s = c - 0.0005 * n
        p = s + n * np.tile([0.0, 0.0005, 0.001], 17 * len(vs))[:, None]
        yield name, s, v, p


def rigid(s, v, p):
    result = [error(lift(s, v, p, rot=ROT, shift=SHIFT), p @ ROT.T + SHIFT)]
    # Complex step for common rotation and translation at the identity.
    delta = 1e-20j
    for axis in E:
        skew = np.cross(axis, E).T
        for rot, shift, target in (
            (E + delta * skew, ZERO, np.cross(axis, p)),
            (E, delta * axis, axis),
        ):
            inc = lift(s, v, p, rot=rot, shift=shift).imag / delta.imag
            result.append(error(inc, target))
    return max(result)


def free_pg(a, v):
    span = np.maximum(np.minimum(v, STEP - v), 0.0)
    return (0.1 * span * np.maximum(a - 0.75 * (0.4 - v / 6), 0.0))[:, None] * E[2]


def run():
    checks = {}
    for name, s, v, points in groups():
        p = s if points is None else points
        checks[name] = {"rigid": rigid(s, v, p)}
        assert checks[name]["rigid"] < TOL
        fixed = name in ("original", "trim", "root")
        for load, q in (("twist", E[0]), ("bend", E[1]), ("mixed", MIXED)):
            b = lift(s, v, p, q)
            if name == "interior":
                check = error(lift(s, v, p, q, shift=SHIFT, rot=ROT), b @ ROT.T + SHIFT)
            else:
                old = move(p, v, matrix, q, segment=int(name == "interface"))
                check = error(b, p if fixed else old)
                if name in ("original", "bond"):
                    contrast = error(old if fixed else b, p)
                    checks[name][load + "_motion"] = contrast
                    assert contrast > TOL
            checks[name][load] = check
            assert check < TOL
        if name == "interior":
            assert np.any((weight(s, v) > 0.1) & (weight(s, v) < 0.9))
        a = invert(*s[:, :2].T)[1]
        if name == "interior":
            checks["pg_motion"] = error(free_pg(a, v), 0)
        else:
            assert error(free_pg(a, v), 0) == 0
    assert checks["pg_motion"] > TOL
    return checks


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
