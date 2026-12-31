"""Combine shared rows only, recording compression and reconstruction errors."""

import json
import sys

import numpy as np
from factor import OUT, solve_upper, thin


def inspect(name):
    n, size, base = (7, 4962, 468) if name == "rear" else (16, 20509, 1169)
    keys = []
    for i in range(n):
        with np.load(OUT / f"{name}{i}.npz") as p:
            ids = p["ids"]
            keys.append(ids)
    hits = np.bincount(np.concatenate(keys))
    assert len(hits) == size and hits.min() == 1
    common = np.r_[np.flatnonzero(hits[base:] > 1) + base, np.arange(base)]
    index = np.full(size, -1)
    index[common] = np.arange(len(common))
    scale = np.zeros(len(common))
    storage = 0
    count = 0
    root = np.zeros((base, base))
    last = np.arange(len(common) - base, len(common))
    peak = 0.0
    for i, ids in enumerate(keys):
        with np.load(OUT / f"{name}{i}.npz") as p:
            d, b, s = p["d"], p["b"], p["s"]
        assert np.all(hits[ids[: len(d)]] == 1)
        idx = index[ids[len(d) :]]
        assert idx.min() >= 0
        scale[idx] += np.sum(s * s, axis=0)
        storage += d.nbytes + b.nbytes
        count += len(d)
        xi = np.cos(np.arange(len(ids)))
        check = solve_upper(d, d @ xi[: len(d)] + b @ xi[len(d) :] - b @ xi[len(d) :])
        peak = max(peak, np.linalg.norm(check - xi[: len(d)]) / np.linalg.norm(xi[: len(d)]))
        used = np.union1d(last, idx)
        a = np.zeros((len(root) + len(s), len(used)))
        a[: len(root), np.searchsorted(used, last)] = root
        a[len(root) :, np.searchsorted(used, idx)] = s
        del root
        root = thin(a)
        del a
        last = used
    assert count + len(common) == size and np.array_equal(last, np.arange(len(common)))
    singular = np.linalg.svd(root / np.sqrt(scale), compute_uv=False)
    ratio = singular[-1] / singular[0]
    result = {
        "private": count,
        "shared": len(common),
        "raw_min": min(singular[-1] ** 2, 1.0),
        "shared_relative": ratio,
        "ranks": [int(sum(singular > tol * singular[0])) for tol in (1e-9, 1e-10, 1e-11)],
        "local_solve": peak,
        "local_bytes": storage,
        "extra_bytes": root.nbytes,
    }
    if singular[-1] ** 2 <= 1e-10:
        trial = np.cos(np.arange(len(common)))
        projected = root @ trial
        recovered = solve_upper(root, projected)
        result["shared_solve"] = np.linalg.norm(recovered - trial) / np.linalg.norm(trial)
        result["shared_residual"] = np.linalg.norm(root @ recovered - projected) / np.linalg.norm(
            projected
        )
    return result


if __name__ == "__main__":
    print(json.dumps(inspect(sys.argv[1]), indent=2, allow_nan=False))
