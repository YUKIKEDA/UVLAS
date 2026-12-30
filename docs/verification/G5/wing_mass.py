"""Independent Decimal reference for P-CURVED-BOX (excluding the beam)."""

from decimal import Decimal as D
from decimal import getcontext
from math import cos, pi

getcontext().prec = 56
K = D(float.fromhex("0x1.74b49cf3902d4p-2"))
B = K - D(".65") / 6
G = 1 + B**2
R = D(".0004") * G.sqrt()
L = D("1.2")
H = D(".0005")
DEPTH = D(".025")


def rule(n):
    for i in range(n):
        x = D(cos(pi * (i + 0.75) / (n + 0.5)))
        for _ in range(12):
            p, q = D(1), D(0)
            for j in range(1, n + 1):
                p, q = ((2 * j - 1) * x * p - (j - 1) * q) / j, p
            dp = n * (q - x * p) / (1 - x * x)
            if abs(p) < D("1e-50"):
                break
            x -= p / dp
        assert abs(p) < D("1e-50")
        yield (1 + x) / 2, 1 / ((1 - x * x) * dp * dp)


def cross(u, v):
    return tuple(u[i - 2] * v[i - 1] - v[i - 2] * u[i - 1] for i in range(3))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def point(a, y, t, tail=False):
    # Material coordinates a,y. Differentiate both tangents and the unit normal.
    if tail:
        k = D(float.fromhex("0x1.665a8349d55e1p-4"))
        taper, c0, f, m, x0, z0 = map(D, [".096", ".16", ".1", "0", "1.2", ".15"])
    else:
        k, taper, c0, f, m, x0, z0 = K, D(1) / 6, D(".4"), D(".2"), D(".04"), D(0), D(0)
    c = c0 - taper * y
    u = (D(1), D(0), f * (c - 2 * a))
    v = (k, D(1), m - f * taper * a)
    r = (x0 + a + k * y, y, z0 + m * y + f * a * (c - a))
    w = cross(u, v)
    length = dot(w, w).sqrt()
    n = tuple(x / length for x in w)

    def tangent(d, da, dy):
        change = tuple(
            p + q for p, q in zip(cross((0, 0, da), v), cross(u, (0, 0, dy)), strict=True)
        )
        proj = dot(change, n)
        return tuple(d[i] + t * (change[i] - n[i] * proj) / length for i in range(3))

    return (
        tuple(r[i] + t * n[i] for i in range(3)),
        tangent(u, -2 * f, -taper * f),
        tangent(v, -taper * f, D(0)),
        n,
    )


def add(out, p, dm):
    x, y, z = p
    for i, v in enumerate((1, x, y, z, x * x, x * y, x * z, y * y, y * z, z * z)):
        out[i] += dm * v


def skin(q, tail):
    out = [D(0)] * 10
    span, half = (D(".5"), D(".0003")) if tail else (L, H)
    for f, df in q:
        y = f * span
        c = D(".16") - D(".096") * y if tail else D(".4") - y / 6
        for h, dh in q:
            for u, du in rule(3):
                p, a, b, n = point(h * c, y, (2 * u - 1) * half, tail)
                add(out, p, 1600 * df * span * dh * c * du * 2 * half * dot(cross(a, b), n))
    return out


def column(out, x, y, area):
    a, v = x - K * y, y
    for _ in range(8):
        (xx, yy, z), u, w, _ = point(a, v, -H)
        if abs(xx - x) + abs(yy - y) < D("1e-48"):
            break
        det = u[0] * w[1] - w[0] * u[1]
        a += ((x - xx) * w[1] - (y - yy) * w[0]) / det
        v += ((y - yy) * u[0] - (x - xx) * u[1]) / det
    assert abs(xx - x) + abs(yy - y) < D("1e-48")
    for d, dd in rule(2):
        add(out, (x, y, z - d * DEPTH), 2700 * area * dd * DEPTH)


def cut(out, q, v):
    # Parametrize the excluded sliver by the material chord coordinate on the edge.
    def edge(a):
        (x, y, _), u, _, _ = point(a, v, -H)
        r = x - D(".26") - B * y
        dr = u[0] - B * u[1]
        return r, dr, y - v + B * r / G, u[1] + B * dr / G

    def solve(target):
        a = D(".65") * (D(".4") - v / 6)
        for _ in range(8):
            r, dr, shift, dl = edge(a)
            step = shift / dl if target is None else (r - target) / dr
            if abs(step) < D("1e-48"):
                return a
            a -= step
        raise ArithmeticError

    a0, a1 = sorted([solve(None), solve(R if v == 0 else -R)])
    volume = D(0)
    for f, df in q:
        r, dr, shift, _ = edge(a0 + f * (a1 - a0))
        area = df * (a1 - a0) * dr * abs(shift)
        volume += area * DEPTH
        for t, dt in q:
            y = v + t * shift - B * r / G
            column(out, D(".26") + B * y + r, y, -area * dt)
    return volume


FRONT = K - D(1) / 24
WIDTH = D(".004")
FRONT_RADIUS = WIDTH * (1 + FRONT**2).sqrt() / 2


def spar(q):
    # Parametrize by material span on the skin. Solve the projected
    # centre-line condition for material chord and differentiate it.
    out = [D(0)] * 10
    for f, df in q:
        v = L * f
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
        tangent = tuple(u[i] * da + w[i] for i in range(3))
        speed = dot(tangent, tangent).sqrt()
        t = tuple(p / speed for p in tangent)
        vertical = tuple((1 if i == 2 else 0) - t[2] * t[i] for i in range(3))
        norm = dot(vertical, vertical).sqrt()
        up = tuple(p / norm for p in vertical)
        wide = cross(up, t)
        centre = (x, y, z - DEPTH / 2)
        for r, dr in rule(2):
            for h, dh in rule(2):
                pos = tuple(
                    centre[i] + (r - D(".5")) * WIDTH * wide[i] + (h - D(".5")) * DEPTH * up[i]
                    for i in range(3)
                )
                add(out, pos, 2700 * df * L * speed * dr * WIDTH * dh * DEPTH)
    return out


def calculate(n):
    q = list(rule(n))
    web = [D(0)] * 10
    for t, dt in q:
        for f, df in q:
            r = (2 * f - 1) * R
            y = L * t - B * r / G
            column(web, D(".26") + B * y + r, y, L * dt * 2 * R * df)
    root, tip = cut(web, q, D(0)), cut(web, q, L)
    parts = [skin(q, False), skin(q, True), web]
    retained = []
    for station in map(D, [".3", ".6", ".9"]):
        notch = [D(0)] * 10
        rib = [D(0)] * 10
        c = D(".4") - station / 6
        for t, dt in q:
            y = station + (2 * t - 1) * D(".0004")
            for f, df in q:
                area = dt * D(".0008") * df
                column(rib, K * station + (D(".1") + D(".8") * f) * c, y, area * D(".8") * c)
                column(rib, D(".26") + B * y + (2 * f - 1) * R, y, -area * 2 * R)
                column(
                    notch,
                    D(".1") + FRONT * y + (2 * f - 1) * FRONT_RADIUS,
                    y,
                    area * 2 * FRONT_RADIUS,
                )
        retained.append([x - y for x, y in zip(rib, notch, strict=True)])
        parts.append(rib)
    parts.append([sum(row) for row in zip(*parts, strict=True)])
    beam = spar(q)
    total = [sum(row) for row in zip(*parts[:3], *retained, beam, strict=True)]
    mass, x, y, z, xx, xy, xz, yy, yz, zz = total
    centre = [x / mass, y / mass, z / mass]
    central = [
        yy + zz - (y * y + z * z) / mass,
        x * y / mass - xy,
        x * z / mass - xz,
        xx + zz - (x * x + z * z) / mass,
        y * z / mass - yz,
        xx + yy - (x * x + y * y) / mass,
    ]
    return [[root, tip], *parts, beam, *retained, total, centre, central]


if __name__ == "__main__":
    low, high = calculate(16), calculate(20)
    for a, b in zip(low, high, strict=True):
        assert all(abs(x - y) < D("1e-34") for x, y in zip(a, b, strict=True))
        print(", ".join(f'"{x:.32e}"' for x in b))
