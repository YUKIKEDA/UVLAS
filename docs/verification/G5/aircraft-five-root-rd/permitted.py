"""Compute both exact kernels of the 63 cell modes joined to the four powers."""

import sys
from pathlib import Path

from curve import Poly, eliminate, s, t, term
from interface import read

MARK = 1024


def eq(column):
    data = sum((term(key).mul_ground(v) for key, v in column.items()), start=Poly(0, s, t))
    d, poly = data.clear_denoms(convert=True)
    assert all(i < 4 and j < 64 for i, j in poly.monoms())
    return int(d), {64 * i + j: int(x) for (i, j), x in poly.terms()}


def kernel(columns):
    rows = []
    for col in columns:
        d, r = eq(col)
        r.update({MARK + k: d * x for k, x in col.items()})
        rows.append(r)
    assert len(rows) == 63 and eliminate(rows, MARK)[0] == 45
    for j in range(1, 5):
        d, r = eq({k: int(x) for (k,), x in Poly((t + 1) ** j, t).terms()})
        r.update({MARK + 3072 + i: d * (1 + i // 7) ** j for i in range(28)})
        rows.append(r)
    rank, free = eliminate(rows, MARK)
    assert rank == 45 and len(free) == 22
    return free


if __name__ == "__main__":
    source, dest = map(Path, sys.argv[1:])
    both = []
    for i in range(2):
        modes = kernel(read(source / f"cell{i}.dat"))
        with (dest / f"kernel{i}.txt").open("w") as f:
            for m in modes:
                print(" ".join(f"{k} {x}" for k, x in sorted(m.items())), file=f)
        both += modes
    assert eliminate(both, 4096)[0] == 22
