"""Project off one selected shared direction with a fixed rank-one update."""

import json
import os
from pathlib import Path

import numpy as np

OUT = Path(os.environ["SELECTED"])


def tests():
    with np.load(OUT / "check16-loads.npz") as f:
        s, g = f["s"], f["shared"]
    e = s @ g
    assert e > 0
    root = np.sqrt(e)
    v = (root * s - g) / e
    dense = np.eye(len(s), dtype=s.dtype) + np.outer(s, v)
    column_error = np.linalg.norm(dense @ s - s / root)
    assert column_error <= 1e-12
    values = {
        "energy": float(e),
        "update": float(np.linalg.norm(v)),
        "direction_error": float(column_error),
    }
    for n in (16, 18):
        with np.load(OUT / f"check{n}-loads.npz") as f:
            assert np.array_equal(f["s"], s)
            f0 = f["shared"] / root
            private = np.linalg.norm(f["rows"]) / root
            work = f["work"] / e
        force = f0 + v * (s @ f0)
        error = np.linalg.norm(force - s)
        check = np.linalg.norm(force - dense.T @ f0)
        total = np.hypot(private, error)
        result = s @ force
        passed = (
            total <= 1e-8
            and max(abs(result - 1), abs(work - 1)) <= 1e-9 + 1e-5
            and abs(work - result) <= 1e-8
        )
        mutation = np.hypot(private, np.linalg.norm(f0 - s))
        assert check <= 1e-12 and mutation > 1e-8
        values[n] = {
            "private": float(private),
            "shared": float(error),
            "total": float(total),
            "work": float(work),
            "result": float(result),
            "delta": float(abs(work - result)),
            "dense_error": float(check),
            "mutation": float(mutation),
            "passed": bool(passed),
        }
    return values


if __name__ == "__main__":
    print(json.dumps(tests(), indent=2, allow_nan=False))
