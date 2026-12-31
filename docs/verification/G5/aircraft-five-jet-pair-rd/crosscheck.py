"""Cross-check previous extended precision at the same stored state."""

import json
from concurrent.futures import ProcessPoolExecutor

import diagnose
import numpy as np
from paired import OUT, add, pair, real, residual


def check(pool):
    g = np.load(diagnose.LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    start = np.load(diagnose.OUT / "state2.npy")
    pair_start = pair(start)
    assert np.array_equal(real(pair_start), start)
    tiny = pair(2.0**-75)
    assert np.array_equal(add(add(pair(1.0), tiny), pair(-1.0)), tiny)
    h = 2.0**-45
    assert np.array_equal(add(add(pair(1 + h), pair(1 - h), True), pair(-1.0)), pair(-h * h))
    r, f, prior = diagnose.direct(pool, start, g)
    t, b, initial = residual(pool, pair_start, g, diagnose.STEP)
    s = np.load(OUT / "state0.npy")
    _, _, current = residual(pool, s, g, diagnose.STEP)
    print(
        json.dumps(
            {
                "prior": prior,
                "initial": initial,
                "difference": float(np.linalg.norm(t - r) / np.linalg.norm(f)),
                "load_change": float(np.linalg.norm(b - f) / np.linalg.norm(f)),
                "current": current,
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        check(pool)
