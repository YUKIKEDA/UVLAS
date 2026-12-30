"""Reference top-to-skin offsets from planar arcs and a Newton solve."""

from decimal import Decimal as D

from spar_mesh import atan, end, trig
from wing_mass import DEPTH, FRONT, WIDTH, H, L, point


def offsets():
    k = (1 + FRONT**2).sqrt()
    for i in range(16):
        y0, z0, m0 = end(L * i / 16)
        y1, z1, m1 = end(L * (i + 1) / 16)
        dl, dz = k * (y1 - y0), z1 - z0
        angle = atan(m1) - atan(m0)
        for t in (D(0), D(".5"), D(1)):
            ratio = trig(t * angle / 2)[1] / trig(angle / 2)[1]
            c, s = trig((t - 1) * angle / 2)
            y, z = y0 + ratio * (c * dl - s * dz) / k, z0 + ratio * (s * dl + c * dz)
            c, s = trig(atan(m0) + angle * t)
            v = L * (i + t) / 16
            mid = (D(".4") - v / 6) / 4
            (px, py, _), *_ = point(mid, v, -H)
            split = (D(".1") + FRONT * py - px) / k
            for w in (-WIDTH / 2, D(0), WIDTH / 2):
                a = mid
                for _ in range(8):
                    (x1, y2, z2), u, *_ = point(a, v, -H)
                    residual = x1 - FRONT * y2 - D(".1") + w * k
                    if abs(residual) < D("1e-48"):
                        break
                    a -= residual / (u[0] - FRONT * u[1])
                assert abs(residual) < D("1e-48")
                dx, dy, dz2 = x1 - D(".1") - FRONT * y, y2 - y, z2 - z
                tangent = (FRONT * dx + dy) / k
                assert abs((FRONT * dy - dx) / k - w) < D("1e-48")
                yield c * tangent + s * dz2, c * dz2 - s * tangent - DEPTH / 2, split


if __name__ == "__main__":
    for values in zip(*offsets(), strict=True):
        print(min(values), max(values))
