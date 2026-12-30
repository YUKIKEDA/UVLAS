"""The web root in the chart of cell (2, 0) of the third panel."""

from functools import lru_cache

from interface import cancel, primitive
from sympy import Poly, symbols
from sympy import Rational as Q

s, t = symbols("s t")
v = (t + 1) * Q(3, 320)
c = Q(2, 5) - v / 6
a = c / 2 + (s + 5) / 80
k = Q(float.fromhex("0x1.74b49cf3902d4p-2"))
b = k - Q(13, 120)
front = k - Q(1, 24)
h = Q(1, 2000)
p = (c - 2 * a) / 5
q = Q(1, 25) - k * p - a / 30
g = 1 + p * p + q * q
m = b * (a + k * v - Q(13, 50)) + v
ell = h * (b * p + q)
curve = Poly(m * m * g - ell * ell, s, t)
scales = [Poly(x, s, t) for x in (4 * g * ell, 2 * m, g * ell)]
CELL = 8 * 3072


def cell_data(column):
    return {key - CELL: value for key, value in column.items() if CELL <= key < CELL + 3072}


def eliminate(cols, cut):
    bank = {}
    kernel = []
    for item in sorted(cols, key=len):
        col = item
        while col:
            key = min(col)
            if key not in bank:
                bank[key] = col
                if key >= cut:
                    kernel.append({k - cut: v for k, v in col.items()})
                break
            col = cancel(col, bank[key], key)
    return len(bank) - len(kernel), kernel


@lru_cache
def term(key):
    n, code = divmod(key, 1024)
    i, j = divmod(code, 32)
    return (scales[n] * Poly(s**i * t**j, s, t)).rem(curve)


def reduce(col):
    data = sum((term(key).mul_ground(val) for key, val in col.items()), start=Poly(0, s, t))
    poly = data.clear_denoms(convert=True)[1]
    assert all(i < 4 and j < 64 for i, j in poly.monoms())
    return primitive({64 * i + j: int(x) for (i, j), x in poly.terms()})
