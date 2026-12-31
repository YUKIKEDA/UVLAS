"""Compare upper-face motions using differences formed before rounding."""

import json
import os
from pathlib import Path

import diagnose
import numpy as np
from linear_observations import aft
from paired import OUT, R, add, pair, real


def observe():
    u = np.load(OUT / "state0.npy")
    first = np.load(Path(os.environ["JET_FIRST"]) / "state0.npy")
    prev = pair(np.load(diagnose.OUT / "state2.npy"))
    q = np.zeros((98937, 4), dtype=R)
    q[84051:] = np.column_stack(
        [real(u), real(add(u, -prev)), real(add(u, -first)), real(add(u, -pair(real(u))))]
    )
    peaks = np.zeros(4, dtype=R)
    n = 0
    for block in aft(q):
        peaks = np.maximum(peaks, np.linalg.norm(block, axis=1).max(axis=0))
        n += len(block)
    assert n == 143360
    print(
        json.dumps(
            {
                "points": n,
                "peak_m": float(peaks[0]),
                "correction_m": float(peaks[1]),
                "change_environment_m": float(peaks[2]),
                "rounding_m": float(peaks[3]),
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    observe()
