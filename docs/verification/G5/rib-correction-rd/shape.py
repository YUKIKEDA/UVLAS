"""A flat PG background and exact face factors in world coordinates."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from volume import extract

K = float.fromhex("0x1.74b49cf3902d4p-2")
FRONT, REAR = K - 1 / 24, K - 13 / 120
D = 0.025
HALF = 0.0004


def limits(y):
    return (
        0.1 + FRONT * y + 0.002 * np.hypot(1, FRONT),
        0.26 + REAR * y - HALF * np.hypot(1, REAR),
    )


def top(x, y):
    u, v = x, y
    for _ in range(10):
        a = u - K * v
        c = 0.4 - v / 6
        p = (c - 2 * a) / 5
        q = 0.04 - K * p - a / 30
        h = 0.0005 / np.sqrt(1 + p * p + q * q)
        u, v = x - h * p, y - h * q
    return 0.04 * v + a * (c - a) / 5 - h, p, q


def line(a, b, n):
    t, w = leggauss(n)
    if b <= a:
        raise ValueError("empty background cell")
    return zip((a + b) / 2 + (b - a) * t / 2, w * (b - a) / 2, strict=True)


def points(order=6):
    knots = [0.34, 0.365, 0.39]
    for y, dy in line(0.6 - HALF, 0.6 + HALF, 4):
        left, right = limits(y)
        for a, b in zip([left, *knots], [*knots, right], strict=True):
            for x, dx in line(a, b, order):
                upper = top(x, y)[0]
                if not (upper - D > 0 and upper < 0.03):
                    raise ValueError("outside")
                for low, high in zip(
                    [upper - D, 0.0075, 0.015, 0.0225], [0.0075, 0.015, 0.0225, upper], strict=True
                ):
                    for z, dz in line(low, high, order):
                        yield x, y, z, dx * dy * dz


def basis(path):
    codes, raw = extract(path, 768)
    field = (codes // 361) % 3
    factor = np.array([1, 1 / 75, 1 / 11250])[field]
    q, _ = np.linalg.qr(raw * factor[:, None], mode="reduced")
    if q.shape[1] != 224:
        raise ValueError("flat rank")
    return codes, q


def chart(x, y, z):
    i, j = np.floor((x.real - 0.315) * 40).astype(int), np.floor(z.real * 4 / 0.03).astype(int)
    cell = 4 * i + j
    return cell, 80 * (x - 0.315) - 2 * i - 1, 8 * z / 0.03 - 2 * j - 1, (0.6 - y) / HALF


def fields(pts, pg):
    x, y, z = pts.T
    cell, u, v, w = chart(x, y, z)
    codes, q = pg
    shapes = np.zeros((len(x), 4, 224))
    for c in range(16):
        ids = cell == c
        local = codes // 1083 == c
        rows = codes[local]
        a, b, k = rows // 19 % 19, rows % 19, rows // 361 % 3

        def powers(s, n, derivative=False, ids=ids):
            if derivative:
                return n * s[ids, None] ** np.maximum(n - 1, 0)
            return s[ids, None] ** n

        X, Z, Y = powers(u, a), powers(v, b), powers(w, k)
        tables = np.stack(
            [
                X * Y * Z,
                80 * powers(u, a, True) * Y * Z,
                -X * powers(w, k, True) * Z / HALF,
                8 / 0.03 * X * Y * powers(v, b, True),
            ],
            axis=1,
        )
        shapes[ids] = tables @ q[local]
    return shapes


def geometry(pts):
    x, y, z = pts.T
    left, right = limits(y)
    s = (x - left) / (right - left)
    height, p, q = top(x, y)
    d = height - z
    ds = (
        np.column_stack([np.ones_like(s), -FRONT + (FRONT - REAR) * s, np.zeros_like(s)])
        / (right - left)[:, None]
    )
    dd = np.column_stack([p, q, -np.ones_like(p)])
    g = s * d
    dg = s[:, None] * dd + d[:, None] * ds
    phi = 4 * (1 - s) * g / D
    grad = 4 * ((1 - s[:, None]) * dg - g[:, None] * ds) / D
    return s, d, g, dg, phi, grad


def corrected(pts, pg):
    raw = fields(pts, pg)
    _, _, _, _, phi, grad = geometry(pts)
    new = raw * phi[:, None, None]
    new[:, 1:] += grad[:, :, None] * raw[:, :1]
    return new
