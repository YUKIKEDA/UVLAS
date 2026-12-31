"""Assemble the seven diagonal blocks and the common border of the tail."""

import sys
from time import perf_counter

import horizontal
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from reuse import OUT, SELECT, expand


def build(i):
    now = perf_counter()
    coords, _ = horizontal.kernels(16)
    transform = np.column_stack(spaces(tail.COMMON, "tail", i, 0))
    assert transform.shape == (1595, 1110)
    upper = np.load(OUT / f"upper{i}.npy", mmap_mode="r")
    result = np.zeros((3, 3, 1110, 1110))
    pos = 0
    for p in range(5):
        with np.load(tail.STRIP / f"tail-{i * 5 + p}.npz") as src:
            keys, coef = src["keys"], src["q"]
        size = coef.shape[1]
        block = np.zeros((3, 3, size, size))
        for cell in range(16):
            g, x, y, dx, dy, _ = coords(i, p, cell)
            phi = basis(keys, coef, cell, x, y, du=dx, dv=dy, g=g)[:, SELECT].copy()
            left = phi.reshape(-1, size).T
            k = expand(upper[16 * p + cell])
            for a in range(3):
                for b in range(a, 3):
                    right = k[:, a::3, b::3].copy() @ phi
                    block[a, b] += left @ right.reshape(-1, size)
        t = transform[pos : pos + size]
        pos += size
        for a in range(3):
            for b in range(a, 3):
                result[a, b] += t.T @ block[a, b] @ t
    assert pos == 1595
    for a in range(3):
        result[a, a] = (result[a, a] + result[a, a].T) / 2
        for b in range(a + 1, 3):
            result[b, a] = result[a, b].T
    k = result.transpose(2, 0, 3, 1).reshape(3330, 3330)
    assert np.array_equal(k, k.T)
    print(i, perf_counter() - now, flush=True)
    np.save(OUT / f"block{i}.npy", k)


if __name__ == "__main__":
    for i in range(int(sys.argv[3]), 7, 4):
        build(i)
