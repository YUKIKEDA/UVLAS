"""Convert the certified integer kernel using two fixed-point working precisions."""

import itertools
import sys


def normalize(col, bits):
    shift = max(abs(v).bit_length() for v in col.values()) - bits
    if shift <= 0:
        return {k: v << (-shift) for k, v in col.items()}
    half = 1 << (shift - 1)
    return {k: x for k, v in col.items() if (x := (v + half) >> shift)}


def reduce(columns, bits):
    pivots = {}
    unit = 1 << bits
    for index, raw in enumerate(columns):
        col = normalize(raw, bits)
        for key, old in pivots.items():
            if key not in col:
                continue
            factor = col[key]
            col = {k: v << bits for k, v in col.items()}
            for k, v in old.items():
                x = col.get(k, 0) - factor * v
                if x:
                    col[k] = x
                else:
                    col.pop(k, None)
            col = normalize(col, bits)
        peak = max(abs(v) for v in col.values())
        pivot = min(k for k, v in col.items() if abs(v) / peak == 1.0)
        sign = 1 if col[pivot] > 0 else -1
        scale = abs(col[pivot])
        pivots[pivot] = {k: (sign * (v << bits) + scale // 2) // scale for k, v in col.items()}
        if pivots[pivot][pivot] != unit:
            raise ValueError("pivot")
        if index % 20 == 0:
            print(index, len(col), file=sys.stderr, flush=True)
        for k, v in sorted(pivots[pivot].items()):
            print(index, k, v / unit)
    if len(pivots) != 324:
        raise ValueError("volume rank")


if __name__ == "__main__":
    lines = (tuple(map(int, line.split())) for line in sys.stdin)
    reduce(
        (
            {key: x for i, key, x in group}
            for _, group in itertools.groupby(lines, key=lambda x: x[0])
        ),
        int(sys.argv[1]),
    )
