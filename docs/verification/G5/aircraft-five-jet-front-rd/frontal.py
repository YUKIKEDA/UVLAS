"""Eliminate each principal block and pass its Schur complement to the next strip."""

import json
from time import perf_counter

import junction
import numpy as np
from combine import page, spans
from measure import rel
from scipy.linalg import solve_triangular
from scipy.linalg.lapack import dpotrf

from structure import OUT, N


def record(row):
    with np.load(OUT / f"layout{row}.npz") as data:
        return data["ids"], int(data["cut"])


def check():
    with np.load(junction.OUT / "wing.npz") as src:
        ref = src["force"]
        u = src["state"]
    f = np.zeros(N)
    drop = np.zeros(N)
    for i in range(16):
        with np.load(OUT / f"force{i}.npz") as data:
            f += data["force"]
            drop += data["mutation"]
    return {"action": rel(f, ref), "work": rel(u @ f, u @ ref), "omitted": rel(f - drop, ref)}


def prepare(row):
    ids, d = record(row)
    n = len(ids)
    a = OUT / f"strip{row}.bin"
    # Store only the lower triangle used by Cholesky and the lower rectangular block.
    file = OUT / f"live{row}.bin"
    with file.open("wb") as stream:
        for sl in spans(n):
            page(a, n, sl).tofile(stream)
    if row < 15:
        tip, k = record(row + 1)
        lookup = np.full(N, -1)
        lookup[ids] = np.arange(n)
        idx = lookup[tip[k:]]
        assert np.all(idx >= 0)
        carry = np.memmap(
            OUT / f"live{row + 1}.bin",
            mode="r",
            dtype=float,
            offset=8 * k * len(tip),
            shape=(len(idx), len(tip)),
        )
        for sl in spans(n):
            selected = np.flatnonzero((idx >= sl.start) & (idx < sl.stop))
            part = page(file, n, sl)
            part[np.ix_(idx[selected] - sl.start, idx)] += carry[selected, k:]
    return ids, d, file


def condense(row, rhs):
    ids, d, file = prepare(row)
    n = len(ids)
    a = np.empty((d, d), order="F")
    for sl in spans(d):
        a[sl] = page(file, n, sl)[:, :d]
    c, info = dpotrf(a, lower=True, clean=False, overwrite_a=True)
    assert info >= 0
    if info:
        return {"strip": row, "info": info, "dof": int(ids[info - 1])}
    np.save(OUT / f"chol{row}.npy", c)
    before = ids[:d]
    after = ids[d:]
    rhs[before] = solve_triangular(c, rhs[before], lower=True)
    if len(after):
        for sl in spans(len(after)):
            block = page(file, n, slice(d + sl.start, d + sl.stop))
            block[:, :d] = solve_triangular(c, block[:, :d].T, lower=True, check_finite=False).T
            rhs[after[sl]] -= block[:, :d] @ rhs[before]
        del c, a, block
        border = np.memmap(file, mode="r+", dtype=float, offset=8 * d * n, shape=(n - d, n))
        # The full Schur block is permuted at the next step.
        for sl in spans(n - d):
            border[sl, d:] -= border[sl, :d] @ border[:, :d].T
    return {"strip": row, "info": 0, "bytes": 8 * n * d}


def back(row, rhs):
    ids, d = record(row)
    c = np.load(OUT / f"chol{row}.npy", mmap_mode="r")
    n = len(ids)
    z = rhs[ids[:d]]
    for sl in spans(n - d):
        block = page(OUT / f"live{row}.bin", n, slice(d + sl.start, d + sl.stop))
        z -= block[:, :d].T @ rhs[ids[d:][sl]]
    rhs[ids[:d]] = solve_triangular(c.T, z)


def action(u):
    f = np.zeros_like(u)
    for row in range(16):
        ids, _ = record(row)
        for sl in spans(len(ids)):
            block = page(OUT / f"strip{row}.bin", len(ids), sl)
            f[ids[sl]] += block @ u[ids]
    return f


def run():
    result = check()
    with np.load(junction.OUT / "wing.npz") as src:
        f = src["rhs"]
        u = src["state"]
    rhs = f.astype(float)
    history = []
    result["steps"] = history
    start = perf_counter()
    for row in reversed(range(16)):
        step = condense(row, rhs)
        history.append(step)
        print(row, step, perf_counter() - start, flush=True)
        if step["info"]:
            return result
    result["elimination_s"] = perf_counter() - start
    start = perf_counter()
    for row in range(16):
        back(row, rhs)
    result["back_s"] = perf_counter() - start
    np.save(OUT / "solution.npy", rhs)
    residual = action(rhs)
    np.save(OUT / "force.npy", residual)
    for j, n in enumerate((16, 18)):
        result[n] = {"load": rel(residual[:, j], f[:, j]), "displacement": rel(rhs[:, j], u)}
    return result


if __name__ == "__main__":
    (OUT / "solve.json").write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
