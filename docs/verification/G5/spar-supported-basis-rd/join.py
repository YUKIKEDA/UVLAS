"""Combine compact coefficient modes supported on two and three adjacent strips."""

import sys
from pathlib import Path

import numpy as np
from traces import null


def join(work, i, length):
    rows = []
    for j in range(i, i + length):
        with np.load(work / f"strip{j}.npz") as f:
            rows.append((f["b"], f["t"]))
    np.cumsum([0, *[b.shape[1] for b, _ in rows]])
    matrix = []
    for j in range(length + 1):
        data = []
        for k, (b, t) in enumerate(rows):
            if j == k:
                data.append(b)
            elif j == k + 1:
                data.append(t)
            else:
                data.append(np.zeros_like(b))
        m = np.column_stack(data)
        matrix.append(m[np.any(m != 0, axis=1)])
    m = np.vstack(matrix)
    number = (16 if length == 2 else 42) + 10 * int(i + length == 16)
    kernel, _, low, high = null(m, number)
    if length == 3:
        first = np.load(work / f"2-{i}.npy")
        last = np.load(work / f"2-{i + 1}.npy")
        shared = np.zeros((len(kernel), first.shape[1] + last.shape[1]))
        shared[: len(first), : first.shape[1]] = first
        shared[-len(last) :, first.shape[1] :] = last
        remove = kernel.T @ shared
        c, scale, _ = np.linalg.svd(remove)
        if scale[-1] < 1e-8:
            raise ValueError("overlap")
        kernel = kernel @ c[:, len(scale) :]
    err = np.max(abs(m @ kernel))
    print(length, i, kernel.shape[1], low, high, err, flush=True)
    np.save(work / f"{length}-{i}.npy", kernel)


if __name__ == "__main__":
    for n in (2, 3):
        for j in range(17 - n):
            join(Path(sys.argv[1]), j, n)
