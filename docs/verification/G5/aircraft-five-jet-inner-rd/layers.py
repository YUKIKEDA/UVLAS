"""Integrate the interior gradients of the vertical members."""

import os
import sys
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import check_axis
import interior
import mapped
import numpy as np
from web_action import NU, E

OUT = Path(os.environ["JET_INNER"])
TABLE = interior.numbering()
PARTS = [(m, i) for m in TABLE for i in range(m.count)]


def stiffness(gram):
    mu = E / (2 * (1 + NU))
    lam = 2 * mu * NU / (1 - 2 * NU)
    trace = sum(gram[j, j] for j in range(3))
    n = len(trace)
    k = np.empty((3 * n, 3 * n))
    for j in range(3):
        for direction in range(j, 3):
            a = gram[j, direction]
            block = lam * a + mu * a.T
            if j == direction:
                block += mu * trace
                block = (block + block.T) / 2
            k[j::3, direction::3] = block
            k[direction::3, j::3] = block.T
    return k


def build(row):
    now = perf_counter()
    m, i = PARTS[row]
    x, w, area = check_axis.horizontal(m, i, 16)
    d, wt = interior.interval(m, i, x, w)
    vol = (wt * area[:, None, None]).ravel()
    size = d.size // len(x)
    pos = np.repeat(x, size)
    width = np.repeat(w, size)
    gram = None
    for start in range(0, d.size, 2048):
        sl = slice(start, start + 2048)
        blocks = mapped.mapped(m, i, pos[sl], width[sl], d.ravel()[sl])
        local = np.concatenate([ids for ids, _ in blocks])
        if gram is None:
            ids = local
            assert len(np.unique(ids)) == len(ids)
            gram = {
                (j, direction): np.zeros((len(ids), len(ids)))
                for j in range(3)
                for direction in range(j, 3)
            }
        else:
            assert np.array_equal(ids, local)
        g = np.concatenate([b[:, 1:] for _, b in blocks], axis=2).transpose(1, 0, 2).copy()
        for direction in range(3):
            scaled = g[direction] * vol[sl, None]
            for j in range(direction + 1):
                gram[j, direction] += g[j].T @ scaled
    k = stiffness(gram)
    idx = (3 * ids[:, None] + np.arange(3)).ravel()
    np.savez(OUT / f"block{row}.npz", idx=idx, k=k, count=d.size)
    print(row, len(idx), d.size, perf_counter() - now, flush=True)


if __name__ == "__main__":
    with patch.object(mapped, "numbering", lambda: TABLE):
        for row in range(int(sys.argv[3]), len(PARTS), 4):
            build(row)
