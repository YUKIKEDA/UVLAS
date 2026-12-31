"""Count actual local right-hand sides and extrapolate measured single-vector work."""

import json
import os
from pathlib import Path

import numpy as np

OUT = Path(os.environ["REFINE"])
PG = Path(os.environ["PRODUCT"]) / "pg"


def run():
    counts = []
    coefficients = 0
    for i in range(16):
        with np.load(PG / f"main{i}.npz") as block:
            rows, cols = block["b"].shape
            counts.append(cols)
            coefficients += rows * cols
    reports = {}
    for name in ["16-prepare", "16-rebuilt", "18-rebuilt", "16-reversed"]:
        reports[name] = json.loads((OUT / name / "result.json").read_text())
    assert reports["16-prepare"]["action"] > 1e-8 and reports["16-reversed"]["action"] > 1e-8
    for n in ["16", "18"]:
        assert reports[n + "-rebuilt"]["action"] <= 1e-8
    return {
        "runs": reports,
        "counts": counts,
        "total": sum(counts),
        "storage": coefficients * np.dtype(np.longdouble).itemsize,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
