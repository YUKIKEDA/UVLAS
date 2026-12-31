"""Freeze the same two displacements for every rule and geometry comparison."""

import json
import os
import sys
from pathlib import Path

import numpy as np
from batch import PG, REAL, join, solve, spaces
from compare_joint import compare

OUT = Path(os.environ["RATIO"])
PREV = Path(os.environ["BATCH"])


def directions():
    saved = {}

    def hook(frame, event, result):
        if frame.f_code is compare.__code__ and event == "return":
            for k in ("u", "b", "h"):
                saved[k] = frame.f_locals[k]

    sys.setprofile(hook)
    try:
        compare()
    finally:
        sys.setprofile(None)
    u, b, h = saved["u"], saved["b"], saved["h"]
    with np.load(PREV / "selected16.npz") as p, np.load(PREV / "selected18.npz") as q:
        delta = (q["defect"] - p["defect"]) @ h
    delta += b @ (u.T @ delta)
    cross = delta - u @ (u.T @ delta)
    left, sigma, right = np.linalg.svd(cross, full_matrices=False)
    v = u @ right[0]
    signs = np.column_stack([v + left[:, 0], v - left[:, 0]]) / np.sqrt(2)
    y = signs + u @ (b.T @ signs)
    return y.astype(REAL), sigma[0]


def freeze():
    y, sigma = directions()
    with np.load(PG / "main-coordinates.npz") as f:
        common = f["common"]
        x = np.zeros_like(y)
        x[common] = solve(f["root"].astype(REAL), y[-len(common) :])
    start = 0
    for row in range(16):
        with np.load(PG / f"main{row}.npz") as f:
            d, b, ids = f["d"].astype(REAL), f["b"].astype(REAL), f["ids"]
        end = start + len(d)
        x[ids[: len(d)]] = solve(d, y[start:end] - b @ x[ids[len(d) :]])
        start = end
    assert start == 17885
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as f:
        free, fixed = f["free"], f["fixed"]
    nodes = np.zeros((12576, 2), dtype=REAL)
    nodes[free] = x[8009:]
    first = np.load(join.RETAIN / "first0.npy").astype(REAL) @ x[:1169]
    nodes[fixed] = first[1595:]
    fields = [first[:1595]]
    with np.load(join.WHOLE / "early/projection0.npz") as f:
        band = f["keep"][456:1210].astype(REAL) @ x[:1169]
    for row in range(1, 16):
        core, shared = spaces(join.COMMON, "coupled", row, 0)
        start = 1169 + (row - 1) * 456
        fields.append(core.astype(REAL) @ x[start : start + 456] + shared.astype(REAL) @ band)
    np.savez(OUT / "fields.npz", nodes=nodes, coeff=np.stack(fields))
    return {"cross": sigma, "max_x": float(abs(x).max())}


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=2, allow_nan=False))
