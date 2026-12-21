"""Independent design experiment. Curved wings, straight finite steady wakes, SI."""

import json
import resource
import sys
from time import perf_counter

import numpy as np
from scipy.linalg import lu_factor, lu_solve


def wing(nx, ny, tail):
    y = np.linspace(0, 0.5 if tail else 1.2, ny + 1)
    c = 0.16 - 0.096 * y if tail else 0.4 - y / 6
    x0 = (1.2 if tail else 0) + y * np.tan(np.deg2rad(5 if tail else 20))
    a = np.linspace(0, 1, nx + 1)[:, None] * c
    z = 0.15 + 0.10 * a * (c - a) if tail else 0.04 * y + 0.20 * a * (c - a)
    p = np.stack(np.broadcast_arrays(x0 + a, y, z), axis=-1)
    panels = np.stack([p[:-1, :-1], p[1:, :-1], p[1:, 1:], p[:-1, 1:]], axis=2)
    far = p[-1] + [128, 0, 0]
    wake = np.stack([p[-1, :-1], far[:-1], far[1:], p[-1, 1:]], axis=1)
    return panels.reshape(-1, 4, 3), wake


def dot(x, y):
    return np.einsum("...i,...i->...", x, y)


def normal_velocity(target, normal, rings):
    # Straight filament integral, zero core. All targets must be off the edges.
    out = np.zeros((len(target), len(rings)))
    for k in range(4):
        r = target[:, None] - rings[:, k]
        s = target[:, None] - rings[:, (k + 1) % 4]
        a = np.sqrt(dot(r, r))
        b = np.sqrt(dot(s, s))
        den = a * b * (a * b + dot(r, s))
        if np.any(den <= 0):
            raise ValueError("singular target")
        out += dot(np.cross(r, s), normal[:, None]) * (a + b) / den
    return out / (4 * np.pi)


def check_square():
    ring = np.array([[[-1.0, -1, 0], [1.0, -1, 0], [1.0, 1, 0], [-1.0, 1, 0]]])
    expected = np.sqrt(2) / np.pi
    v = normal_velocity(np.zeros((1, 3)), np.array([[0.0, 0, 1]]), ring)
    np.testing.assert_allclose(v, expected, rtol=1e-14, atol=0)
    reverse = normal_velocity(np.zeros((1, 3)), np.array([[0.0, 0, 1]]), ring[:, ::-1])
    np.testing.assert_allclose(reverse, -expected, rtol=1e-14, atol=0)


def run(scale):
    check_square()
    begin = perf_counter()
    main, mw = wing(4 * scale, 10 * scale, False)
    tail, tw = wing(2 * scale, 5 * scale, True)
    panels = np.concatenate([main, tail])
    n = len(panels)
    x = panels.mean(axis=1)
    normal = np.cross(panels[:, 2] - panels[:, 0], panels[:, 3] - panels[:, 1])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    if not np.all(normal[:, 2] > 0):
        raise ValueError("orientation")
    a = np.empty((n, n), order="F")
    for first in range(0, n, 16):
        block = slice(first, first + 16)
        args = x[block], normal[block]
        a[block] = normal_velocity(*args, panels)
        a[block, len(main) - len(mw) : len(main)] += normal_velocity(*args, mw)
        a[block, -len(tw) :] += normal_velocity(*args, tw)
    built = perf_counter()
    lu = lu_factor(a)
    factored = perf_counter()
    rhs = -normal @ np.array([[20.0, 0, 0], [0.0, 0, 1]]).T
    circulation = lu_solve(lu, rhs[:, 0])
    solved = perf_counter()
    extra = lu_solve(lu, rhs[:, 1])
    done = perf_counter()
    gamma = np.column_stack([circulation, extra])
    err = np.max(np.abs(a @ gamma - rhs), axis=0) / np.max(np.abs(rhs), axis=0)
    if not np.all(err < 1e-10):
        raise ArithmeticError(err)
    # A missing cross-wing term must be visible in the original equations.
    lost = np.max(np.abs(a[len(main) :, : len(main)] @ circulation[: len(main)]))
    if not lost > 1e-10:
        raise ArithmeticError("insensitive to missing main wing")
    print(
        json.dumps(
            {
                "panels": n,
                "build_s": built - begin,
                "lu_s": factored - built,
                "first_s": solved - factored,
                "next_s": done - solved,
                "residual": err.tolist(),
                "omitted_m_s": float(lost),
                "peak_KiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            }
        )
    )


if __name__ == "__main__":
    run(int(sys.argv[1]))
