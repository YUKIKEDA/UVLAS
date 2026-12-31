"""Project auxiliary columns off PG columns in private and shared subspaces."""

import json
import os
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

SRC = Path(os.environ["PAIRED"]) / "16"
DST = Path(os.environ["PGFIRST"])


def diagnose(a):
    sigma = np.linalg.svd(a, compute_uv=False)
    return {
        "min_sq": sigma[-1] ** 2,
        "ratio": sigma[-1] / sigma[0],
        "ranks": [int(sum(sigma > t * sigma[0])) for t in [1e-9, 1e-10, 1e-11]],
    }


def prepare():
    with np.load(SRC / "main-coordinates.npz") as f:
        old, shared, y = f["root"], f["common"], f["y"]
    seam = 97 * 15
    order = np.r_[seam : len(shared), :seam]
    common = shared[order]
    assert np.array_equal(common[:1169], np.arange(1169))
    a = old[:, order]
    q, root = np.linalg.qr(a)
    projected = solve_triangular(root, a.T, trans="T").T
    whole = diagnose(projected)
    whole["orthogonal_error"] = np.linalg.norm(projected - q)
    groups = [slice(0, 1169)] + [slice(1169 + 97 * i, 1169 + 97 * (i + 1)) for i in range(15)]
    separate = np.column_stack([np.linalg.qr(a[:, k])[0] for k in groups])
    local = diagnose(separate)
    if local["min_sq"] > 1e-10:
        raise RuntimeError("Local projection requires a physical test as well")
    y[common, 1] = q.T @ y[shared, 1]
    x = np.zeros_like(y)
    x[common] = solve_triangular(root, y[common])
    extent = []
    residual = []
    nbytes = 0
    for i in range(16):
        with np.load(SRC / f"main{i}.npz") as f:
            ids, d, b = f["ids"], f["d"], f["b"]
        n = len(d)
        pg = ids[:n] < 8009
        assert pg.sum() == (456 if i else 0)
        perm = np.r_[np.flatnonzero(pg), np.flatnonzero(~pg)]
        ids[:n] = ids[:n][perm]
        q, r = np.linalg.qr(d[:, perm])
        bb = q.T @ b
        keep = ids[:n]
        rhs = y[keep] - bb @ x[ids[n:]]
        x[keep] = solve_triangular(r, rhs)
        extent.append(np.max(abs(x[keep, 2])))
        residual.append(np.linalg.norm(d[:, perm] @ x[keep] + b @ x[ids[n:]] - q @ y[keep], axis=0))
        np.savez(DST / f"main{i}.npz", ids=ids, d=r, b=bb)
        nbytes += r.nbytes + bb.nbytes
    np.savez(DST / "main-coordinates.npz", x=x, y=y, root=root, common=common)
    return {
        "whole": whole,
        "separate": local,
        "rows": extent,
        "over": int(sum(e > 1e-12 for e in extent)),
        "private_bytes": nbytes,
        "global_bytes": root.nbytes,
        "separate_bytes": 8 * (1169**2 + 15 * 97**2),
        "private_error": np.max(residual, axis=0).tolist(),
        "peak": abs(x).max(axis=0).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(prepare(), indent=2, allow_nan=False))
