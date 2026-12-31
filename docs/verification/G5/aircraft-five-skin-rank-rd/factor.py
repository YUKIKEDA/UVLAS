"""Block QR reduction of a scalar mass evaluation map."""

import os
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

OUT = Path(os.environ["SKINRANK"])


def thin(a):
    return np.linalg.qr(a, mode="r")


def depth(m):
    return np.linalg.qr(np.sqrt(1600 * m.vol)[:, :, None] * m.basis, mode="r")


def split(name, i, a, ids, private):
    norms = np.linalg.norm(a, axis=0)
    assert a.shape[1] == len(ids)
    r = thin(a)
    n = private
    d = r[:n, :n]
    b = r[:n, n:]
    s = r[n:, n:]
    assert np.all(norms[:n] > 0)
    sigma = np.linalg.svd(d / norms[:n], compute_uv=False)
    ranks = [int(sum(sigma > tol * sigma[0])) for tol in (1e-9, 1e-10, 1e-11)]
    np.savez(OUT / f"{name}{i}.npz", ids=ids, d=d, b=b, s=s, norms=norms)
    return {
        "row": i,
        "private": int(n),
        "ranks": ranks,
        "mass_min": sigma[-1] ** 2,
        "condition": (sigma[0] / sigma[-1]) ** 2,
    }


def solve_upper(a, b):
    return solve_triangular(a, b, check_finite=False)
