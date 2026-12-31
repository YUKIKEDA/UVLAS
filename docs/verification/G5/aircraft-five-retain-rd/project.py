"""Reconstruct a root in the admissible space without imposing the end independently."""

import json
import sys
from pathlib import Path

import numpy as np
from assemble import spaces
from evaluate import load_strip
from lift import native
from recover import reduce
from scipy.linalg import block_diag
from volume import extract


def trial(strip, common, whole, dest, order, *, joint=False):
    q, stats = reduce(strip, whole, order)
    assert stats["ratio"] <= 1e-9
    end = native(strip, "coupled", 0)[520:]
    with np.load(whole / "early" / f"projection{order}.npz") as f:
        keep = f["keep"]
    parent = block_diag(np.column_stack(spaces(common, "coupled", 0, order)), np.eye(28))
    old = parent @ keep
    a, b, keys = load_strip(strip, "coupled", 0)
    if joint:
        out = np.vstack([end, b[keys >= 5120]])
        mat = np.vstack([q, out @ q[:1595]])
        rhs = np.vstack([old, out @ old[:1595]])
        projected, _, rank, singular = np.linalg.lstsq(mat, rhs, rcond=None)
        assert rank == 524
        info = {"fit_condition": singular[0] / singular[-1]}
    else:
        projected = q.T @ old
        info = {}
    new = q @ projected
    np.save(dest / f"first{order}.npy", new)
    y = np.zeros((10240, 1169))
    y[keys] = b @ new[:1595]
    _, b2, k2 = load_strip(strip, "coupled", 1)
    z = np.zeros_like(y)
    z[k2] = b2 @ (spaces(common, "coupled", 1, order)[1] @ keep[456:1210])
    with np.load(strip / "coupled-3.npz") as f:
        ids = f["keys"] < 3072
        tags = np.r_[f["keys"][ids], 3072:3100]
        cell = np.vstack([f["q"][ids] @ new[945:1270], new[1595:]])
    ids, values = extract(whole / f"kernel{order}.txt", 768)
    allowed = np.zeros((len(tags), 22))
    allowed[np.searchsorted(tags, ids)] = values
    modes = np.linalg.qr(allowed)[0]
    residuals = {
        "chord": np.max(abs(a @ new[:1595])),
        "root": np.max(abs(y[:5120])),
        "join": np.max(abs(y[5120:] + z[:5120])),
        "fixed": np.max(abs(cell - modes @ (modes.T @ cell))),
        "native": np.max(abs(end @ (new[:1595] - old[:1595]))),
    }
    return info | {
        "pass": bool(max(residuals.values()) <= 1e-9),
        "errors": residuals,
        "change": np.linalg.norm(old - new, ord=2),
        "bytes": new.nbytes,
    }


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    mode = sys.argv[1]
    assert mode in ("direct", "joint")
    orders = [trial(*map(Path, sys.argv[2:]), i, joint=(mode == "joint")) for i in range(2)]
    print(json.dumps(orders, indent=2, allow_nan=False))
