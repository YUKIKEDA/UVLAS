"""Evaluate the simultaneous identity criterion for the two frozen directions."""

import json
import os
from pathlib import Path

import numpy as np

OUT = Path(os.environ["RATIO"])


def run():
    a = np.longdouble("1e-8")
    limit = (1 + a) / (1 - a)
    measurements = []
    for n in (16, 18):
        rows = np.stack([np.load(OUT / f"{n}-{i}.npy") for i in range(2)], axis=1).reshape(
            16, 2, 2, 2
        )
        measurements.append(rows.sum(axis=0))
    p, q = measurements
    assert np.all(p > 0) and np.all(q > 0)
    ratio = q / p
    out = {"lower": float(1 / limit), "upper": float(limit)}
    for i, key in enumerate(["stored", "rebuilt"]):
        out[key] = {
            "first": p[i].astype(float).tolist(),
            "second": q[i].astype(float).tolist(),
            "delta": (ratio[i] - 1).astype(float).tolist(),
            "outside": ((ratio[i] > limit) | (ratio[i] < 1 / limit)).tolist(),
            "evaluation_change": float(np.max(abs(ratio[i, 0] - ratio[i, 1]))),
        }
    out["geometry_change"] = float(np.max(abs(ratio[0] - ratio[1])))
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
