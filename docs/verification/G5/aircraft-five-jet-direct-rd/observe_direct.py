"""Compare physical displacements before and after projection to binary64."""

import json

import numpy as np
from actual import R
from diagnose import OUT, PREVIOUS
from linear_observations import aft


def observe():
    steps = json.loads((OUT / "result.json").read_text())["steps"]
    modes = [np.load(PREVIOUS / "trial32-4.npy").astype(R)]
    modes.extend(np.load(OUT / f"state{i}.npy") for i, r in enumerate(steps) if "alpha" in r)
    modes.append(modes[-1].astype(float))
    q = np.zeros((98937, len(modes)), dtype=R)
    q[84051:] = np.column_stack(modes)
    changes = np.zeros(len(modes) - 1, dtype=R)
    peaks = np.zeros(len(modes), dtype=R)
    n = 0
    for block in aft(q):
        changes = np.maximum(changes, np.linalg.norm(np.diff(block, axis=2), axis=1).max(axis=0))
        peaks = np.maximum(peaks, np.linalg.norm(block, axis=1).max(axis=0))
        n += len(block)
    assert n == 143360
    print(
        json.dumps(
            {"peak_m": peaks.astype(float).tolist(), "change_m": changes.astype(float).tolist()},
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    observe()
