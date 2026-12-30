"""Represent the first span interface from the supported integer lifts."""

from math import comb

from curve import eliminate
from interface import primitive, read
from strip import SHIFT, original


def endpoints(work):
    interface = []
    for n in (2, 3):
        for col in read(work / f"0-{n}-0.common"):
            interface.append({i: v for i, v in col.items() if i < 104})
    _, basis = eliminate(interface, 0)
    assert len(basis) == 26
    for col in basis:
        out = {}
        for idx, value in col.items():
            p, f = divmod(idx, 26)
            field, k = (1, f) if f < 13 else (0, f - 13) if f < 24 else (2, f - 24)
            for u in range(4):
                offset = 16384 + (7 + p) * 512 + u * 128 + field * 32
                for j in range(k + 1):
                    factor = comb(k, j) * ((2 * u + 1) * 8 - 31) ** (k - j) * 8**j * 31 ** (12 - k)
                    out[offset + j] = out.get(offset + j, 0) + value * factor
        yield primitive({i: v for i, v in out.items() if v})


def space(src, work):
    columns = list(original(src))
    for group in ([], list(endpoints(work))):
        rank, free = eliminate(columns + group, SHIFT)
        assert len(columns) == 1270
        assert rank == 1024 and free
        yield free
