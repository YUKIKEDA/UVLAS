"""Algebraic independence checks and modular lower bounds on the root curve."""

from functools import lru_cache

import numpy as np
from curve import Poly, a, c, curve, ell, front, g, h, k, m, p, q, s, t
from sympy import Rational as Q
from sympy import sqrt_mod

P = 65003


def field(x):
    n, d = x.as_numer_denom()
    return int(n) * pow(int(d), -1, P) % P


@lru_cache
def terms(x):
    return [(i, j, field(z)) for (i, j), z in Poly(x, s, t).terms()]


def at(f, u, y):
    return sum(z * pow(u, i, P) * pow(y, j, P) for i, j, z in terms(f)) % P


def points():
    te = -c / 5
    other = Q(1, 25) - k * te - c / 30
    assert not ((1 + front**2) ** Q(1, 2)).is_rational
    width = int(sqrt_mod(field(1 + front**2), P))
    f = curve.clear_denoms(convert=True)[1]
    assert int(f.LC()) % P
    metric_poly = Poly(1 + te**2 + other**2, t).clear_denoms(convert=True)[1]
    assert metric_poly.degree() == 2 and metric_poly.is_sqf
    assert metric_poly.gcd(f.discriminant()).degree() == 0
    assert f.degree(s) == 4 and f.total_degree() == 4
    irred = non_square = None
    data = []
    for y in range(1, 500):
        poly = Poly(f.eval(t, y).as_expr(), s, modulus=P)
        if irred is None and poly.is_irreducible:
            irred = y
        roots = poly.ground_roots()
        for value, power in roots.items():
            if power != 1:
                continue
            u = int(value) % P
            den = at(ell, u, y)
            if not den:
                continue
            inv = -at(m, u, y) * pow(den, -1, P) % P
            metric = at(g, u, y)
            assert inv * inv * metric % P == 1
            end_metric = at(1 + te**2 + other**2, u, y)
            if not end_metric:
                continue
            end = int(pow(end_metric, (P - 1) // 2, P))
            if end == P - 1:
                if non_square is None:
                    non_square = [u, y, end_metric]
                continue
            w = at(c / 4 - a, u, y) - inv * at(h * (p - front * q), u, y)
            for z in sqrt_mod(end_metric, P, all_roots=True):
                edge = at(-3 * c / 4, u, y) - pow(int(z), -1, P) * at(
                    h * (te - front * other), u, y
                )
                d = (edge + width * field(Q(1, 500))) % P
                if d:
                    r = (w + width * field(Q(1, 500))) * pow(d, -1, P) % P
                    data.append((u, y, inv, r))
        if len(data) >= 160 and irred is not None and non_square is not None:
            return data, {
                "prime": P,
                "width": width,
                "irreducible": irred,
                "non_square": non_square,
                "points": len(data),
            }
    raise ValueError("insufficient samples")


def rank(matrix):
    x = matrix.copy() % P
    n = 0
    for col in x.T:
        ids = np.flatnonzero(col[n:])
        if not len(ids):
            continue
        i = n + ids[0]
        x[[i, n]] = x[[n, i]]
        x[n] = x[n] * pow(int(col[n]), -1, P) % P
        x[n + 1 :] = (x[n + 1 :] - np.outer(col[n + 1 :], x[n])) % P
        n += 1
    return n


def inspect(points, free):
    @lru_cache
    def sample(key):
        f, code = divmod(key, 1024)
        i, j = divmod(code, 32)
        return np.array(
            [
                pow(u, i, P) * pow(y, j, P) * (4, -2 * pow(inv, 3, P), 1)[f] % P
                for u, y, inv, r in points
            ]
        )

    pg = np.column_stack([sum(sample(key) * (x % P) for key, x in col.items()) for col in free]) % P
    z = np.array(
        [
            [pow(y + 1, j, P) * pow(r, i, P) % P for i in range(7) for j in range(1, 5)]
            for u, y, inv, r in points
        ]
    )
    return {"pg": rank(pg), "z": rank(z), "combined": rank(np.column_stack([pg, z]))}
