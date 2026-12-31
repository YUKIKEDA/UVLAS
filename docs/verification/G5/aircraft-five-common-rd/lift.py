"""Link both native endpoints to the orthogonal strip volume coordinates."""

import json
import sys
from math import comb
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, solve_triangular
from volume_basis import UNIT


def native(strip, base, i):
    blocks = []
    for p in range(5):
        idx = 5 * i + p
        with np.load(strip / f"{base}-{idx}.npz") as f:
            r = f["r"]
        data = np.zeros((2, 104, len(r)))
        with (strip / f"{base}-{idx}.fixed").open() as f:
            for j, line in enumerate(f):
                pairs = iter(map(int, line.split()))
                values = {}
                for k, x in zip(pairs, pairs, strict=True):
                    cell, term = divmod(k, 3072)
                    s, t = divmod(cell, 4)
                    if t not in (0, 3):
                        continue
                    field, code = divmod(term, 1024)
                    a, b = divmod(code, 32)
                    assert a <= (10, 12, 1)[field]
                    key = (t // 3, 26 * s + (13, 0, 24)[field] + a)
                    values[key] = values.get(key, 0) + (x if t or not b % 2 else -x)
                for key, value in values.items():
                    data[(*key, j)] = value / UNIT
        assert j + 1 == len(r)
        blocks.append([solve_triangular(r.T, m.T, lower=True).T for m in data])
    return np.vstack([block_diag(*side) for side in zip(*blocks, strict=True)])


def inject(main, i, end):
    if end and i == (15 if main else 6):
        return np.eye(520)
    length = 32 - i if main else 70 - 3 * i
    inv = length / (4 * (length - end * (1 if main else 3)))
    t = np.zeros((520, 130))
    for p in range(5):
        for s in range(4):
            x = (2 * s + 1) * inv - 1
            for off, n in [(0, 13), (13, 11), (24, 2)]:
                for k in range(n):
                    for j in range(k + 1):
                        t[(4 * p + s) * 26 + off + j, p * 26 + off + k] = (
                            comb(k, j) * x ** (k - j) * inv**j
                        )
    return t


def build(strip, shared, folder, base, i):
    main = base == "coupled"
    rank = 491 if main else 553
    b = native(strip, base, i)
    t = block_diag(inject(main, i, 0), inject(main, i, 1))
    for order in (0, 1):
        with np.load(shared / f"{base}-{i}-{order}.npz") as f:
            space = np.column_stack([f["inside"], f["seam"]])
        physical = b @ space
        u, s, vt = np.linalg.svd(physical[::-1] if order else physical, full_matrices=True)
        if order:
            u = u[::-1]
        right = space @ vt[:rank].T
        core = space @ vt[rank:].T
        assert core.shape == (1595, 456 if main else 642)
        target = u[:, :rank].T @ t
        stats = {
            "s": s[rank - 1],
            "next": s[rank],
            "residual": np.max(abs(b @ core)),
            "condition": s[0] / s[rank - 1],
        }
        name = folder / f"{i}-{order}"
        np.savez(name.with_suffix(".npz"), core=core, right=right, target=target, s=s[:rank])
        name.with_suffix(".json").write_text(json.dumps(stats, allow_nan=False) + "\n")
        print(base, i, order, stats, flush=True)


if __name__ == "__main__":
    a, b, c, offset, step = sys.argv[1:]
    for k in range(int(offset), 23, int(step)):
        key = "coupled" if k < 16 else "tail"
        build(Path(a), Path(b), Path(c) / key, key, k if k < 16 else k - 16)
