"""Displace actual material points and perturb their world coordinates."""

import numpy as np
from domain import HALF, RADIUS, REAR, G
from edge import invert
from mapped import WEB, numbering
from tensor import modes


def interior(m, i, long, w, d, *, q):
    s, t = m.local(i, long, w, d)
    val = modes(s, t, w) @ q[numbering()[m][i]]
    return m.factor(long, w, d)[:, None] * val


def sample(m, i, xyz, q):
    x, y, z = xyz.T
    d = invert(x, y)[0][:, 2] - z

    def web(xloc):
        r = xloc - 0.26 - REAR * y
        station = y + REAR * r / G
        ids = np.searchsorted(WEB.knots[1:-1], station.real)
        if not np.all(ids == ids[0]):
            raise ValueError("unexpected span")
        return interior(WEB, ids[0], station, -r / RADIUS, d, q=q)

    if not m.mid:
        return web(x)
    w = (y - m.mid) / HALF
    delta = interior(m, i, x, w, d, q=q)
    a, b = m.bounds(w)
    if m.part == 1:
        delta += ((x - a) / (b - a))[:, None] * web(b)
    elif m.part == 2:
        delta += web(a)
    return delta


def reference(m, i, xyz, q):
    base = sample(m, i, xyz, q)
    cols = [base]
    for vector in np.eye(3):
        cols.append(sample(m, i, xyz + vector * 1.0e-20j, q).imag / 1.0e-20)
    return np.stack(cols, axis=1)
