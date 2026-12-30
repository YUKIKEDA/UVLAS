"""Evaluate the mapped web and rib functions and their exact product derivatives."""

from functools import lru_cache

import numpy as np
from domain import HALF, HEIGHT, RADIUS, REAR, WEB_STEP, D, G, members, web_end
from edge import along, invert
from geometry import B, K, normal
from numpy.polynomial.legendre import legder, legval
from tensor import indices, normalization, slots, values

WEB, *RIBS = members()
X, Y, Z = np.eye(3)


@lru_cache
def numbering():
    count = 0
    table = {}
    for m in [WEB, *RIBS]:
        ids = slots(m.count)
        table[m] = count + ids
        count += ids.max() + 1
    assert count == 6706
    return table


def curve(field, x):
    a = values(field, x)
    da = np.zeros_like(a)
    p = (9, 8, 1)[field]
    cells = np.minimum((4 * x).astype(int), 3)
    scale = np.sqrt(4 * (2 * np.arange(p + 1) + 1))[:, None]
    for j, poly in enumerate(normalization(field).reshape(4, p + 1, -1)):
        ids = cells == j
        da[ids] = 8 * legval(x[ids] * 8 - 2 * j - 1, legder(poly * scale)).T
    return a, da


def chart(s, t, w):
    out = np.empty((len(s), 4, 224))
    j = 0
    for f in range(3):
        a, da = curve(f, s)
        b, db = curve(f, t)
        left, right = values(f, np.array([0.0, 1.0]))
        b -= (1 - t[:, None]) * left + t[:, None] * right
        db += left - right
        b[:, 0], b[:, 1] = 1 - t, t
        db[:, 0], db[:, 1] = -1.0, 1.0
        for group in indices(f):
            for u, v in group:
                factor = b[:, v] if v >= 0 else 1.0
                z = a[:, u] * w**f
                out[:, 0, j] = z * factor
                out[:, 1, j] = da[:, u] * w**f * factor
                out[:, 2, j] = z * db[:, v] if v >= 0 else 0.0
                out[:, 3, j] = a[:, u] * factor * f * w ** (f - 1) if f else 0.0
                j += 1
    return out


def elevation(x, y):
    _, a, v = invert(x, y)
    p = (0.4 - v / 6 - 2 * a) / 5
    q = 0.04 - K * p - a / 30
    return np.column_stack([p, q])


def root_slope(w):
    r = -w * RADIUS
    v = np.zeros_like(w)
    _, a = along(v, r)
    n = normal(a, v)
    delta = np.array([0.4, 1 / 30 - 0.4 * K, 0])
    dn = (delta - (n @ delta)[:, None] * n) * n[:, 2:]
    dy = -0.0005 * dn[:, 1] / (1 - 0.0005 * (dn[:, 0] - REAR * dn[:, 1]))
    return np.where(web_end(0.0, r) > 0.0, -RADIUS * (dy + REAR / G), 0.0)


def fields(m, i, long, w, d, *, dl, dw, dd, factor, grad):
    start, end = m.knots[i : i + 2]
    s, t = m.local(i, long, w, d)
    dt = dl / (end - start)
    dx, dy = m.horizontal(long, w)
    p, q = elevation(dx, dy).T
    if m.mid:
        top = p[:, None] * dl + (q * HALF)[:, None] * dw
    else:
        top = (p * REAR + q)[:, None] * dl + ((q * REAR - p) * RADIUS / G)[:, None] * dw
    ds = (top - dd - (m.center(end) - m.center(start)) * dt) / HEIGHT
    phi = chart(s, t, w)
    gradient = np.stack((ds, dt, dw), axis=2) @ phi[:, 1:]
    scale = (factor * d) / D
    derivative = (d[:, None] * grad + factor[:, None] * dd) / D
    phi[:, 1:] = scale[:, None, None] * gradient + derivative[:, :, None] * phi[:, :1]
    phi[:, :1] *= scale[:, None, None]
    return numbering()[m][i], phi


def mapped(m, i, long, w, d):
    x, y = m.horizontal(long, w)
    p, q = elevation(x, y).T
    dd = np.column_stack((p, q, -np.ones_like(p)))

    def repeat(axis):
        return np.broadcast_to(axis, dd.shape)

    if not m.mid:
        dl = repeat((REAR * X + Y) / G)
        dw = repeat((REAR * Y - X) / RADIUS)
        low = m.bounds(w)[0]
        r = np.minimum(1.0, (long - low) / (WEB_STEP - low))
        grad = (dl - (1 - r)[:, None] * root_slope(w)[:, None] * dw) / (WEB_STEP - low)[:, None]
        grad[long >= WEB_STEP] = 0.0
        return [fields(m, i, long, w, d, dl=dl, dw=dw, dd=dd, factor=r, grad=grad)]
    left, right = m.bounds(w)
    r = (long - left) / (right - left)
    a, b = ((0.0, B), (B, REAR), (REAR, 0.0))[m.part]
    dr = (X - (a + (b - a) * r)[:, None] * Y) / (right - left)[:, None]
    factor = (1 - r, 4 * r * (1 - r), r)[m.part]
    grad = (-dr, 4 * (1 - 2 * r)[:, None] * dr, dr)[m.part]
    result = [
        fields(m, i, long, w, d, dl=repeat(X), dw=repeat(Y / HALF), dd=dd, factor=factor, grad=grad)
    ]
    if m.part:
        sign = -1 if m.part == 1 else 1
        length = y + REAR * RADIUS * sign / G
        part = np.searchsorted(WEB.knots[1:-1], length)
        if not np.all(part == part[0]):
            raise ValueError("split at web seam")
        factor = r if sign < 0 else np.ones_like(r)
        grad = dr if sign < 0 else repeat(0.0 * X)
        result.append(
            fields(
                WEB,
                part[0],
                length,
                -sign * np.ones_like(w),
                d,
                dl=repeat(Y),
                dw=repeat(0.0 * Y),
                dd=dd,
                factor=factor,
                grad=grad,
            )
        )
    return result
