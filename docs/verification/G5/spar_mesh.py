"""Independent planar circular arc and rotating rectangle, P-CURVED-BOX."""

from decimal import Decimal as D

from wing_mass import DEPTH, FRONT, WIDTH, H, L, add, point, rule, spar


def end(v):
    a = (D(".4") - v / 6) / 4
    for _ in range(8):
        (x, y, z), u, w, _ = point(a, v, -H)
        gap = x - FRONT * y - D(".1")
        den = u[0] - FRONT * u[1]
        if abs(gap) < D("1e-48"):
            break
        a -= gap / den
    assert abs(gap) < D("1e-48")
    da = (FRONT * w[1] - w[0]) / den
    slope = (w[2] + da * u[2]) / (w[1] + da * u[1]) / (1 + FRONT**2).sqrt()
    return (y, z - DEPTH / 2, slope)


def atan(x):
    assert abs(x) < D(".1")
    return sum(x ** (2 * i + 1) * (-1) ** i / (2 * i + 1) for i in range(32))


def trig(x):
    assert abs(x) < D(".1")
    prev = D(1)
    c, s = D(1), D(0)
    for i in range(1, 21):
        prev *= x / (2 * i - 1)
        s += prev
        prev *= -x / (2 * i)
        c += prev
    return c, s


def discrete(count, n):
    out = [D(0)] * 10
    q = list(rule(n))
    k = (1 + FRONT**2).sqrt()
    peak = D(0)
    start = end(D(0))
    for index in range(count):
        last = end(L * (index + 1) / count)
        y0, z0, m0 = start
        y1, z1, m1 = last
        dl, dz = k * (y1 - y0), z1 - z0
        angle = atan(m1) - atan(m0)
        length = (dl**2 + dz**2).sqrt() * angle / (2 * trig(angle / 2)[1])
        # Ratio of the partial chord length to the full chord length.
        for t, dt in q:
            ratio = trig(t * angle / 2)[1] / trig(angle / 2)[1]
            c, s = trig((t - 1) * angle / 2)
            y, z = y0 + ratio * (c * dl - s * dz) / k, z0 + ratio * (s * dl + c * dz)
            if t == D(".5"):
                ref_y, ref_z, _ = end(L * (index + t) / count)
                peak = max(peak, (((y - ref_y) * k) ** 2 + (z - ref_z) ** 2).sqrt())
            c, s = trig(atan(m0) + angle * t)
            for u, du in rule(2):
                for v, dv in rule(2):
                    w, h = (u - D(".5")) * WIDTH, (v - D(".5")) * DEPTH
                    x = D(".1") + FRONT * y
                    p = (x - (w + FRONT * s * h) / k, y + (FRONT * w - s * h) / k, z + c * h)
                    add(out, p, 2700 * length * dt * WIDTH * du * DEPTH * dv)
        start = last
    return out, peak


if __name__ == "__main__":
    continuous = spar(list(rule(20)))
    for count in (8, 16, 32):
        moments, peak = discrete(count, 9)
        check, _ = discrete(count, 7)
        assert all(abs(x - y) < D("1e-45") for x, y in zip(moments, check, strict=True))
        print(count, "midpoint", peak)
        print(", ".join(f'"{x:.40e}"' for x in moments))
        print("mass error", moments[0] - continuous[0])
        print(
            "max second error",
            max(abs(x - y) for x, y in zip(moments[4:], continuous[4:], strict=True)),
        )
