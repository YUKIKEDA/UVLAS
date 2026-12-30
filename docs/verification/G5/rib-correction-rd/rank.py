"""Rank before correction: top first, followed by the two oblique side cuts."""

import json
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path

import sympy as sp
from interface import cancel, read


def top_kernel(path):
    pivots = {}
    rest = []
    for vector in read(path):
        x = vector
        while True:
            keys = [k for k in x if k // 1083 % 4 == 3]
            if not keys:
                rest.append(x)
                break
            k = min(keys)
            if k not in pivots:
                pivots[k] = x
                break
            x = cancel(x, pivots[k], k)
    return len(pivots), rest


def sides(cols):
    sweep = F(float.fromhex("0x1.74b49cf3902d4p-2"))
    slopes = [sweep - F(1, 24), sweep - F(13, 120)]
    radicals = [sp.sqrt(1 + b * b) for b in slopes]
    domain = sp.QQ.algebraic_field(*radicals)
    terms = []
    for end, b in enumerate(slopes):
        s = domain.from_sympy(radicals[end])
        mid = (F(1, 10) if end == 0 else F(13, 50)) + b * F(3, 5) - F(315, 1000)
        intercept = domain.convert(80 * mid - 1 - 6 * end) + s * domain.convert(
            F(80, 500) if end == 0 else F(-80, 2500)
        )
        slope = domain.convert(-80 * b * F(3, 100))
        terms.append((intercept, slope))
    rows = [{} for _ in cols]
    for out, terms_in in zip(rows, cols, strict=True):
        for k, value in terms_in.items():
            cell, poly = divmod(k, 1083)
            axis, j = divmod(cell, 4)
            if axis not in (0, 3):
                continue
            power, ij = divmod(poly, 361)
            u, v = divmod(ij, 19)
            a, b = terms[axis // 3]
            for t in range(u + 1):
                idx = (axis, j, v, power + t)
                add = (
                    domain.convert(F(value * comb(u, t), 2 if power == 2 else 1))
                    * a ** (u - t)
                    * b**t
                )
                out[idx] = out.get(idx, domain.zero) + add
    pivots = {}
    for row in rows:
        x = {k: v for k, v in row.items() if v}
        while x:
            k = min(x)
            if k not in pivots:
                pivots[k] = x
                break
            old = pivots[k]
            m = x[k] / old[k]
            for key, value in old.items():
                y = x.get(key, domain.zero) - m * value
                if y:
                    x[key] = y
                else:
                    x.pop(key, None)
    return [sum(k[0] == i for k in pivots) for i in (0, 3)]


if __name__ == "__main__":
    n, vectors = top_kernel(Path(sys.argv[1]))
    ranks = sides(vectors)
    print(
        json.dumps(
            {
                "top": n,
                "front": ranks[0],
                "additional_rear": ranks[1],
                "total": n + sum(ranks),
                "remaining": len(vectors) - sum(ranks),
            },
            indent=2,
        )
    )
