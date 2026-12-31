"""Solve the constrained tail action with two independently integrated loads."""

import json
from time import perf_counter

import numpy as np
from measure import OUT, TAIL, rel
from scipy.linalg import cho_solve, cholesky, solve_triangular

INSIDE = 1926
S = 1404


def local(i):
    return slice(S + i * INSIDE, S + (i + 1) * INSIDE)


def matrix(i):
    return np.load(OUT / f"block{i}.npy", mmap_mode="r")


def action(u, cross=True):
    out = np.zeros_like(u)
    for i in range(7):
        k = matrix(i)
        sl = local(i)
        if cross:
            z = k @ np.r_[u[sl], u[:S]]
            out[sl] = z[:INSIDE]
            out[:S] += z[INSIDE:]
        else:
            out[sl] = k[:INSIDE, :INSIDE] @ u[sl]
            out[:S] += k[INSIDE:, INSIDE:] @ u[:S]
    return out


def factor():
    schur = np.zeros((S, S))
    factors = []
    for i in range(7):
        k = matrix(i)
        L = cholesky(k[:INSIDE, :INSIDE], lower=True)
        B = solve_triangular(L, k[:INSIDE, INSIDE:], lower=True)
        schur += k[INSIDE:, INSIDE:] - B.T @ B
        factors.append((L, B))
    return factors, cholesky(schur, lower=True)


def solve(factors, h, f):
    rhs = f[:S].copy()
    u = np.zeros_like(f)
    for i, (L, B) in enumerate(factors):
        sl = local(i)
        u[sl] = solve_triangular(L, f[sl], lower=True)
        rhs -= B.T @ u[sl]
    u[:S] = cho_solve((h, True), rhs)
    for i, (L, B) in enumerate(factors):
        sl = local(i)
        u[sl] = solve_triangular(L.T, u[sl] - B @ u[:S])
    return u


def run():
    loads = []
    for n in (16, 18):
        with np.load(TAIL / f"tail{n}.npz") as data:
            if n == 16:
                u = data["u"]
            else:
                assert np.array_equal(u, data["u"])
            loads.append(data["load"])
    f = np.column_stack(loads)
    assert f.shape == (14886, 2)
    start = perf_counter()
    force = action(u)
    report = {
        "action_s": perf_counter() - start,
        "bytes": 7 * matrix(0).nbytes,
        "relative_force": [rel(force, x) for x in loads],
        "omitted": rel(action(u, False), loads[0]),
    }
    start = perf_counter()
    factors, h = factor()
    report.update(
        factor_s=perf_counter() - start,
        factor_bytes=h.nbytes + sum(L.nbytes + B.nbytes for L, B in factors),
    )
    start = perf_counter()
    x = solve(factors, h, f)
    report.update(solve_s=perf_counter() - start)
    residual = action(x)
    for j, n in enumerate((16, 18)):
        report[n] = {
            "relative_residual": rel(residual[:, j], loads[j]),
            "relative_displacement": rel(x[:, j], u),
            "shared": rel(x[:S, j], u[:S]),
            "internal": rel(x[S:, j], u[S:]),
        }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
