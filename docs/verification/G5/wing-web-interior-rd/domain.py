"""Straight PG backgrounds with physical cuts and a common height at every seam."""

from dataclasses import dataclass
from itertools import pairwise

import numpy as np
from edge import RADIUS, REAR, G, along, invert
from geometry import SCALE, B, K
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

HALF = 0.0004
D = 0.025
HEIGHT = 0.030
WEB_STEP = 1.2 / 17


def web_end(station, r):
    v = np.full_like(r, station)
    return along(v, r)[0][:, 1] + REAR * r / G


def rib_limits(y, mid):
    c = 0.4 - mid / 6
    return (
        K * mid + 0.1 * c + 0 * y,
        0.1 + B * y - 0.002 * SCALE,
        0.1 + B * y + 0.002 * SCALE,
        0.26 + REAR * y - RADIUS,
        0.26 + REAR * y + RADIUS,
        K * mid + 0.9 * c + 0 * y,
    )


@dataclass(frozen=True)
class Member:
    mid: float
    part: int
    knots: tuple

    @property
    def count(self):
        return len(self.knots) - 1

    def bounds(self, w):
        if self.mid:
            limits = rib_limits(self.mid + HALF * w, self.mid)
            return limits[2 * self.part : 2 * self.part + 2]
        r = -RADIUS * w
        return np.maximum(0, web_end(0.0, r)), np.minimum(1.2, web_end(1.2, r))

    def horizontal(self, long, w):
        if self.mid:
            return long, self.mid + HALF * w
        r = -RADIUS * w
        return 0.26 + REAR * long + r / G, long - REAR * r / G

    def center(self, long):
        x, y = self.horizontal(long, 0.0)
        a = x - K * y
        return 0.04 * y + 0.2 * a * (0.4 - y / 6 - a)

    def local(self, i, long, w, d):
        start, end = self.knots[i : i + 2]
        t = (long - start) / (end - start)
        line = (1 - t) * self.center(start) + t * self.center(end)
        z = invert(*self.horizontal(long, w))[0][:, 2]
        return (z - d - line + 0.028) / HEIGHT, t

    def factor(self, long, w, d):
        low, high = self.bounds(w)
        if not self.mid:
            ratio = np.minimum(1.0, (long - low) / (WEB_STEP - low))
        else:
            r = (long - low) / (high - low)
            ratio = (1 - r, 4 * r * (1 - r), r)[self.part]
        return d / D * ratio


def members():
    yield Member(0.0, 0, tuple(np.linspace(0.0, 1.2, 18)))
    for mid, n in ((0.3, 6), (0.6, 5), (0.9, 5)):
        limits = rib_limits(mid + HALF * np.array([-1.0, 1.0]), mid)
        grid = np.linspace(limits[0][0], limits[-1][0], n + 1)[1:-1]
        for part in range(3):
            left, right = limits[2 * part : 2 * part + 2]
            knots = (min(left), *(x for x in grid if max(left) < x < min(right)), max(right))
            yield Member(mid, part, knots)


def gauss(a, b, n):
    q, w = leggauss(n)
    return a + (b - a) * (1 + q) / 2, (b - a) * w / 2


def quadrature(member, i):
    cuts = [-1.0, 1.0]
    if not member.mid and i in (0, 16):
        edge = 0.0 if not i else 1.2
        cuts.insert(
            1, brentq(lambda w: web_end(edge, np.array([-RADIUS * w]))[0] - edge, -1.0, 1.0)
        )
    first, last = member.knots[i : i + 2]
    if member.mid:
        for knot in np.linspace(first, last, 5)[1:-1]:
            for side in member.bounds(np.array([-1.0, 1.0])):
                if min(side) < knot < max(side):
                    cuts.append(-1 + 2 * (knot - side[0]) / (side[1] - side[0]))
        cuts.sort()
    data = []
    for a, b in pairwise(cuts):
        for w, dw in zip(*gauss(a, b, 4), strict=True):
            low, high = member.bounds(np.array([w]))
            knots = np.linspace(first, last, 5)
            knots = np.unique(np.clip(knots, low[0], high[0]))
            assert len(knots) > 1
            for u, v in pairwise(knots):
                long, dl = gauss(u, v, 11)
                s, t = member.local(i, long, w + 0 * long, 0.0)
                assert (
                    min(s) > 0.75
                    and max(s) < 1
                    and min(s) > D / HEIGHT
                    and max(s) - D / HEIGHT < 0.25
                )
                for j in range(4):
                    bot = np.maximum(j / 4, s - D / HEIGHT)
                    top = np.minimum((j + 1) / 4, s)
                    z, dz = gauss(bot[:, None], top[:, None], 11)
                    mass = 2700 * (HALF if member.mid else RADIUS) * dw * dl[:, None] * HEIGHT * dz
                    data.append(
                        np.stack(
                            [
                                z,
                                z * 0 + t[:, None],
                                z * 0 + w,
                                z * 0 + long[:, None],
                                (s[:, None] - z) * HEIGHT,
                                mass,
                            ]
                        )
                    )
    return np.concatenate(data, axis=1).reshape(6, -1)
