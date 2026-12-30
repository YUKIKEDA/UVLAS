"""Exact integer strip constraints and raw volume coefficient projections."""

from functools import lru_cache
from math import comb

from curve import cell_data
from interface import primitive, read

SHIFT = 1 << 16


@lru_cache
def side(idx, key):
    cell, term = divmod(key, 3072)
    u, v = divmod(cell, 4)
    field, code = divmod(term, 1024)
    i, j = divmod(code, 32)
    assert i + j < 32
    result = []
    # Contact constraints use the two independent polynomial fields.
    if (idx, u) in ((0, 3), (1, 0)):
        result.append(
            (idx * 8192 + 2048 * v + 1024 * int(field == 1) + code, 1 if field == 2 else 4, 0)
        )

    def at(edge, piece, degree, value, power=0):
        result.append((16384 + edge * 512 + piece * 128 + field * 32 + degree, value, power))

    if not v:
        at(3 + idx, u, i, (-1) ** j)
    if v == 3:
        at(7 + idx, u, i, 1)
    if u == 0 and idx:
        at(idx - 1, v, j, -((-1) ** i))
    if u == 3 and idx < 3:
        for n in range(i + 1):
            at(idx, v, j + n, comb(i, n) * (31 - 2 * v) ** (i - n) * (-1) ** n, i)
    return result


def original(src):
    for idx in range(4):
        for column in read(src / f"{idx}.vol"):
            terms = {}
            for key, value in column.items():
                for row, x, e in side(idx, key):
                    assert e < 32
                    terms[row] = terms.get(row, 0) + (x * value << (5 * (32 - e)))
            if idx == 2:
                for key, value in cell_data(column).items():
                    terms[SHIFT + key] = value << 160
            yield primitive({k: v for k, v in terms.items() if v})
