"""Check the increment bounds and compare every common accepted state."""

import json
import os
from pathlib import Path

import numpy as np
from adaptive import RUN, next_trial
from linear_observations import aft
from paired import R, add, real


def check_steps():
    count = 0
    for s in range(8, 128):
        for d in range(1, min(128 - s, s, 16) + 1):
            for n in range(9):
                for accepted in (True, False):
                    p, k, stop = next_trial(s, d, accepted, n)
                    assert p == s + (d if accepted else 0)
                    assert 0 <= k <= 16 and p + k <= 128 and k <= p
                    assert (k == 0) == (stop is not None)
                    assert (stop is not None) == (p == 128 or (not accepted and d == 1))
                    if k:
                        expected = (2 * d if n <= 4 else d) if accepted else d // 2
                        assert k == min(128 - p, 16, expected)
                    count += 1
    return count


def states(root):
    records = json.loads((root / "result.json").read_text())
    return {r["end"] for r in records["trials"] if r["status"] == "accepted"}


def common_values(first, units):
    x = np.load(first / f"state{units}.npy")
    y = np.load(RUN / f"state{units}.npy")
    q = np.zeros((98937, 3), dtype=R)
    q[84051:] = np.column_stack([real(x), real(y), real(add(x, -y))])
    peaks = np.zeros(3, dtype=R)
    points = 0
    for block in aft(q):
        peaks = np.maximum(peaks, np.linalg.norm(block, axis=1).max(axis=0))
        points += len(block)
    assert points == 143360 and peaks[0] > 0
    return {
        "step": units,
        "points": points,
        "first_m": float(peaks[0]),
        "second_m": float(peaks[1]),
        "difference_m": float(peaks[2]),
        "relative": float(peaks[2] / peaks[0]),
    }


if __name__ == "__main__":
    first = Path(os.environ["JET_CHAIN"])
    common = sorted(states(first) & states(RUN))
    result = {"step_checks": check_steps(), "shared": [common_values(first, i) for i in common]}
    print(json.dumps(result, indent=2, allow_nan=False))
