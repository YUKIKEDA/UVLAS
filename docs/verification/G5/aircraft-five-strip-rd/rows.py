"""Project the original contact and chord polynomials before conversion to double."""

import sys
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path

from volume_basis import UNIT


@lru_cache
def mapping(main, i, p, key):
    cell, term = divmod(key, 3072)
    s, t = divmod(cell, 4)
    field, code = divmod(term, 1024)
    a, b = divmod(code, 32)
    out = []
    if main and p == 1 and s <= 1:
        out.append(
            (
                4096 + 8192 * s + 2048 * t + 1024 * int(field == 1) + code,
                (UNIT, -UNIT // 2, UNIT // 4)[field],
            )
        )
    if s == 0 and p:
        out.append(((p - 1) * 1024 + 128 * t + 32 * field + b, -((-1) ** a) * UNIT))
    if s == 3 and p < 4:
        shrink = Fraction(1, 32 - i) if main else Fraction(3, 70 - 3 * i)
        x = 1 - shrink * (2 * t + 1)
        for j in range(a + 1):
            out.append(
                (
                    p * 1024 + 128 * t + 32 * field + b + j,
                    round(comb(a, j) * x ** (a - j) * (-shrink) ** j * UNIT),
                )
            )
    return out


def rows(folder, base, i):
    result = {}
    col = 0
    for p in range(5):
        with (folder / f"{base}-{5 * i + p}.fixed").open() as f:
            for line in f:
                items = iter(map(int, line.split()))
                for k, y in zip(items, items, strict=True):
                    for row, factor in mapping(base == "coupled", i, p, k):
                        data = result.setdefault(row, {})
                        data[col] = data.get(col, 0) + factor * y
                col += 1
    assert col == 1595
    with (folder / f"{base}-{i}.rows").open("w") as out:
        for row in sorted(result):
            text = []
            for j, y in result[row].items():
                x = (y + UNIT // 2) // UNIT
                if x:
                    text.extend((str(j), str(x)))
            if text:
                print(" ".join(text), file=out)
    mapping.cache_clear()


if __name__ == "__main__":
    rows(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
