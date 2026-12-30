"""Exact common kernel with scale preserved between cell and nodal values."""

import sys
from pathlib import Path

from curve import Poly, eliminate, s, t, term
from shared import space
from volume import extract

TAG = 1024


def marker(col):
    data = sum((term(key).mul_ground(v) for key, v in col.items()), start=Poly(0, s, t))
    d, poly = data.clear_denoms(convert=True)
    assert all(i < 4 and j < 64 for i, j in poly.monoms())
    return int(d), {64 * i + j: int(x) for (i, j), x in poly.terms()}


def permitted(cols):
    bank = []
    for col in cols:
        scale, r = marker(col)
        r.update({TAG + i: x * scale for i, x in col.items()})
        bank.append(r)
    for k in range(1, 5):
        scale, r = marker({j: int(x) for (j,), x in Poly((t + 1) ** k, t).terms()})
        for i in range(28):
            r[TAG + 3072 + i] = scale * (1 + i // 7) ** k
        bank.append(r)
    rank, modes = eliminate(bank, TAG)
    assert rank == 43 and len(modes) == 9
    return modes


def run(src, work, out):
    modes = permitted(list(space(src, work))[1])
    path = out / "allowed.txt"
    with path.open("w") as f:
        for col in modes:
            print(" ".join(f"{i} {x}" for i, x in col.items()), file=f)
    print("bits", max(abs(v).bit_length() for col in modes for v in col.values()))
    keys, data = extract(path, 768)
    print("shape", len(keys), data.shape)


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
