"""Compare the two accepted endpoints at the same physical load."""

import json
import os
from pathlib import Path

import numpy as np
from linear_observations import aft
from paired import R, add, real


def compare():
    first = Path(os.environ["JET_CHAIN"])
    second = Path(os.environ["JET_CURVE"])
    direct = json.loads((second / "correct.json").read_text())
    records = json.loads((first / "result.json").read_text())["trials"]
    attempts = [r for r in records if r["end"] <= 8]
    assert direct["status"] == "accepted" and direct["end"] == 8
    assert attempts[-1]["status"] == "accepted" and attempts[-1]["end"] == 8
    x = np.load(first / "state8.npy")
    y = np.load(second / "solution.npy")
    q = np.zeros((98937, 3), dtype=R)
    q[84051:] = np.column_stack([real(x), real(y), real(add(x, -y))])
    peaks = np.zeros(3, dtype=R)
    n = 0
    for block in aft(q):
        peaks = np.maximum(peaks, np.linalg.norm(block, axis=1).max(axis=0))
        n += len(block)
    assert n == 143360

    def count(records):
        steps = [s for trial in records for s in trial["corrections"]]
        return {"updates": len(steps), "line_candidates": sum(len(s["line"]) for s in steps)}

    result = {
        "first_m": float(peaks[0]),
        "second_m": float(peaks[1]),
        "difference_m": float(peaks[2]),
        "relative": float(peaks[2] / peaks[0]),
        "points": n,
        "all_first": count(attempts),
        "accepted_first": count([r for r in attempts if r["status"] == "accepted"]),
        "second": count([direct]),
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    compare()
