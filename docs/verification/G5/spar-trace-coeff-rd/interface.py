"""Exact strip-edge matching. The carried values are common polynomials."""

from functools import reduce
from math import gcd
from pathlib import Path


def read(path):
    rows = []
    with path.open() as stream:
        for line in stream:
            tokens = iter(map(int, line.split()))
            rows.append(dict(zip(tokens, tokens, strict=True)))
    return rows


def primitive(x):
    if x:
        d = reduce(gcd, x.values())
        if d != 1:
            for k in x:
                x[k] //= d
    return x


def cancel(x, old, k):
    a, b = x[k], old[k]
    d = gcd(a, b)
    a //= d
    b //= d
    y = {key: v * b for key, v in x.items()}
    for key, v in old.items():
        value = y.get(key, 0) - a * v
        if value:
            y[key] = value
        else:
            y.pop(key, None)
    return primitive(y)


def system(work, row, n, reverse):
    bank = {}
    expressions = []
    for i in range(n):
        tip = row + i == 15
        data = read(work / f"{row + i}.basis")
        if len(data) != (127 if tip else 75):
            raise ValueError("incomplete trace basis")
        for terms in data:
            residual = {}
            for key, value in terms.items():
                if key < 104:
                    residual[104 * i + key] = value
                else:
                    if not tip:
                        residual[104 * i + key] = -value
                    residual[2048 + 104 * i + key - 104] = value
            while True:
                active = [k for k in residual if k < 2048]
                if not active:
                    marker = {k - 2048: v for k, v in residual.items()}
                    if not marker:
                        raise ValueError("vanished independent term")
                    expressions.append(marker)
                    break
                k = max(active) if reverse else min(active)
                if k not in bank:
                    bank[k] = residual
                    break
                residual = cancel(residual, bank[k], k)
    if len(expressions) != (0, 0, 16, 42)[n] + ((78 if n == 1 else 88) if row + n == 16 else 0):
        raise ValueError("unexpected supported trace count")
    return expressions


def extract(work, row, n, reverse):
    expressions = system(work, row, n, reverse)
    with (work / f"{row}-{n}-{reverse}.common").open("w") as out:
        for col in expressions:
            for k, v in sorted(col.items()):
                print(k, v, end=" ", file=out)
            print(file=out)
    print(
        row,
        n,
        reverse,
        len(expressions),
        max((abs(v).bit_length() for col in expressions for v in col), default=0),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    work = Path(sys.argv[1])
    for i in range(int(sys.argv[2]), 16, int(sys.argv[3])):
        for length in range(1, min(4, 17 - i)):
            for direction in (0, 1):
                extract(work, i, length, direction)
