"""Reverse only the equation rows and compare the resulting subspaces."""

import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import join
import numpy as np
import traces

original = traces.null


def reverse(a, count):
    return original(a[::-1], count)


def vectors(work, i, length):
    if length == 1:
        return np.load(work / f"strip{i}.npz")["core"]
    u = np.load(work / f"{length}-{i}.npy")
    rows = []
    for j in range(i, i + length):
        with np.load(work / f"strip{j}.npz") as data:
            rest = data["rest"]
        n = rest.shape[1]
        rows.append(rest @ u[:n])
        u = u[n:]
    return np.vstack(rows)


def discrepancy(a, b):
    q = np.linalg.qr(a, mode="reduced")[0]
    v = np.linalg.qr(b, mode="reduced")[0]
    return float(np.linalg.norm(v - q @ (q.T @ v), ord=2))


def check(work, other):
    result = {}
    for src in work.iterdir():
        if src.name.endswith((".wide", ".map.npy")) or (
            src.stem.isdigit() and src.suffix == ".npz"
        ):
            (other / src.name).symlink_to(src.resolve())
    with patch.object(traces, "null", reverse), patch.object(join, "null", reverse):
        for row in range(16):
            traces.strip(other, row)
        for n in (2, 3):
            for row in range(17 - n):
                join.join(other, row, n)
    for n in (1, 2, 3):
        result[str(n)] = [
            discrepancy(vectors(work, j, n), vectors(other, j, n)) for j in range(17 - n)
        ]
    return result


if __name__ == "__main__":
    from contextlib import redirect_stdout

    with TemporaryDirectory() as tmp, redirect_stdout(sys.stderr):
        result = check(Path(sys.argv[1]), Path(tmp))
    stable = max(max(a) for a in result.values()) <= 1e-6
    print(json.dumps({"sine": result, "stable": stable}, indent=2, allow_nan=False))
    raise SystemExit(not stable)
