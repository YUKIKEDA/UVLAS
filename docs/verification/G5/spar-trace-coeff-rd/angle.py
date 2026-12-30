"""Bound the global principal angle without forming the full projection matrix."""

import json
import sys
from pathlib import Path

import numpy as np
from assembled import norm
from compact import build, gather
from traces import traces


def remove(fields, core):
    block = fields.reshape(16, 1270, -1)
    return (block - core @ (core.transpose(0, 2, 1) @ block)).reshape(len(fields), -1)


def basis(source, work, direction):
    modes, _ = build(work, direction)
    core = []
    shared = np.zeros((20320, 468))
    for row in range(16):
        ids, x = gather(modes, row)
        core.append(np.linalg.qr(x[:, ids < 3936], mode="reduced")[0])
        shared[1270 * row : 1270 * (row + 1), ids[ids >= 3936] - 3936] = x[:, ids >= 3936]
    core = np.stack(core)
    q, r = np.linalg.qr(remove(shared, core), mode="reduced")
    angle = float(np.linalg.norm(remove(q, core) - q, ord=2))
    # Restore orthogonality after cancellation in the shared QR.
    q = np.linalg.qr(remove(q, core), mode="reduced")[0]
    err = 0.0
    previous = 0
    for i, v in enumerate(q.reshape(16, 1270, 468)):
        a, b, t = traces(source, i)
        err = max(err, norm(a @ v), norm(b @ v + previous))
        previous = t @ v
    return q, core, {"trace": err, "roundoff": angle, "condition": float(np.linalg.cond(r))}


def run(source, work):
    x, a, m = basis(source, work, 0)
    y, b, n = basis(source, work, 1)
    e = remove(y, a)
    e -= x @ (x.T @ e)
    lower = float(np.linalg.norm(e, ord=2))
    separate = max(np.linalg.norm(v - u @ (u.T @ v), ord=2) for u, v in zip(a, b, strict=True))
    upper = lower + separate
    return {
        "lower": lower,
        "upper": upper,
        "separate": separate,
        "estimates": [m, n],
        "stable": bool(upper <= 1e-6),
    }


if __name__ == "__main__":
    result = run(Path(sys.argv[1]), Path(sys.argv[2]))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["stable"])
