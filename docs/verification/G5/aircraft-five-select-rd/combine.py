"""Combine every private contribution with the shared transpose."""

import json
import os
from pathlib import Path

import numpy as np
from sample import PG, REAL, solve

OUTPUT = Path(os.environ["SELECTED"])


def combine(prefix):
    with np.load(PG / "main-coordinates.npz") as src:
        s = src["y"][src["common"], 1].astype(REAL)
        s /= np.linalg.norm(s)
        root = src["root"].astype(REAL)
    values = np.zeros_like(s)
    work = transpose = REAL(0)
    rows = []
    for i in range(16):
        with np.load(OUTPUT / f"{prefix}-{i}.npz") as src:
            rows.append(np.linalg.norm(src["private"]))
            values += src["shared"]
            work += src["work"]
            transpose += src["transpose"]
    shared = solve(root, values, transpose=True) - s * transpose
    np.savez(OUTPUT / f"{prefix}-loads.npz", s=s, shared=shared, work=work, rows=rows)
    projected = s @ shared
    inside = np.linalg.norm(rows)
    outer = np.linalg.norm(shared - s)
    distance = np.hypot(inside, outer)
    passed = (
        distance <= 1e-8
        and abs(work - projected) <= 1e-8
        and max(abs(work - 1), abs(projected - 1)) <= 1e-9 + 1e-5
    )
    return {
        "rows": list(map(float, rows)),
        "private": float(inside),
        "shared": float(outer),
        "total": float(distance),
        "direct": float(work),
        "by_transpose": float(projected),
        "difference": float(abs(work - projected)),
        "passed": bool(passed),
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {name: combine(name) for name in ["prepare16", "check16", "check18"]},
            indent=2,
            allow_nan=False,
        )
    )
