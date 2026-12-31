"""Inspect dual force and displacement scaling in constrained coordinates."""

import json
import os
from pathlib import Path

import frontal
import numpy as np
import recover
from pressure import LOAD


def scale(tail):
    diag = np.zeros(14886 if tail else 84051)
    if tail:
        for row in range(7):
            d = recover.matrix(row).diagonal()
            diag[recover.local(row)] = d[: recover.INSIDE]
            diag[: recover.S] += d[recover.INSIDE :]
    else:
        for row in range(16):
            ids, _ = frontal.record(row)
            for sl in frontal.spans(len(ids)):
                block = frontal.page(frontal.OUT / f"strip{row}.bin", len(ids), sl)
                diag[ids[sl]] += block[:, sl].diagonal()
    assert np.min(diag) > 0
    return np.sqrt(diag)


def compare(d, u, f):
    return [float(np.linalg.norm(u / a) / np.linalg.norm(f / a)) for a in (1, d)]


def baseline():
    with np.load(LOAD / "solution.npz") as src:
        f = src["rhs"][:, 4].astype(float)
        e = src["load"][:, 4] - f
    with np.load(Path(os.environ["JET_BALANCE"]) / "state.npz") as src:
        load = src["load"][:, 0]
        r = src["residual"][:, 0]
    report = {}
    for name, sl in (("main", slice(0, 84051)), ("tail", slice(84051, None))):
        d = scale(name == "tail")
        report[name] = {
            "scale_spread": float(max(d) / min(d)),
            "linear": compare(d, e[sl], f[sl]),
            "nonlinear": compare(d, r[sl], load[sl]),
        }
    return report


if __name__ == "__main__":
    print(json.dumps(baseline(), indent=2, allow_nan=False))
