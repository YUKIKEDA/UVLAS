"""Integrate Legendre factors in physical depth before applying gradients."""

from functools import lru_cache
from unittest.mock import patch

import mapped
import numpy as np
from domain import HALF, HEIGHT, RADIUS, REAR, D, G
from numpy.polynomial.legendre import legint, legvander
from tensor import normalization, values

R = np.longdouble


@lru_cache
def primitives(f):
    p = (9, 8, 1)[f]
    weights = np.sqrt(4 * (2 * np.arange(p + 1) + 1))
    coeff = normalization(f).reshape(4, p + 1, -1) * weights[None, :, None]
    result = []
    for a in coeff.astype(R):
        b = multiply_x(a)
        c = multiply_x(b)
        result.append([legint(x, axis=0) for x in (a, b, c)])
    return result


def depth(f, s):
    scale = R(HEIGHT) / 8
    s = s.astype(R)
    total = 0
    for j, coeff in enumerate(primitives(f)):
        x = 8 * s - 2 * j - 1
        hi = np.clip(x, -1, 1)
        lo = np.clip(x - R(D) / scale, -1, 1)
        moments = []
        for a in coeff:
            diff = legvander(hi, len(a) - 1) - legvander(lo, len(a) - 1)
            moments.append(diff @ a)
        b, c, e = moments
        x = x[:, None]
        total += np.stack(
            [scale * b, scale**2 * (x * b - c), scale**3 * (x * x * b - 2 * x * c + e)]
        )
    bottom = values(f, np.asarray(s - R(D) / R(HEIGHT), dtype=float))
    deriv = HEIGHT * np.stack([total[0] - D * bottom, 2 * total[1] - D**2 * bottom])
    return total.astype(float), deriv.astype(float)


def chart(s, t, w):
    data = [depth(f, s) for f in range(3)]
    original = mapped.curve

    def moment(k):
        def curve(f, x):
            if x is s:
                a, b = data[f]
                return a[k], b[max(0, k - 1)]
            return original(f, x)

        with patch.object(mapped, "curve", curve):
            return mapped.chart(s, t, w)

    return np.stack([moment(k) for k in range(3)], axis=1)


def fields(m, i, long, w, d, *, dl, dw, dd, factor, grad):
    start, end = m.knots[i : i + 2]
    s, t = m.local(i, long, w, 0.0)
    dt = dl / (end - start)
    x, y = m.horizontal(long, w)
    p, q = mapped.elevation(x, y).T
    if m.mid:
        top = p[:, None] * dl + (q * HALF)[:, None] * dw
    else:
        top = (p * REAR + q)[:, None] * dl + ((q * REAR - p) * RADIUS / G)[:, None] * dw
    ds = (top - dd - (m.center(end) - m.center(start)) * dt) / HEIGHT
    transform = np.stack([ds, dt, dw], axis=2)
    phi = chart(s, t, w)
    a = factor[:, None, None, None]
    val = a * (transform[:, None] @ phi[:, 1:, 1:])
    val += grad[:, None, :, None] * phi[:, 1:, :1] + a * dd[:, None, :, None] * phi[:, :2, :1]
    return mapped.numbering()[m][i], val / D


def integrate(m, i, long, w):
    with patch.object(mapped, "fields", fields):
        return mapped.mapped(m, i, long, w, 0.0)


def multiply_x(a):
    result = np.zeros((len(a) + 1, a.shape[1]), dtype=R)
    n = np.arange(len(a), dtype=R)[:, None]
    result[1:] += a * ((n + 1) / (2 * n + 1))
    result[:-2] += a[1:] * (n[1:] / (2 * n[1:] + 1))
    return result
