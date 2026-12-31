"""Compare force and tangent in full and restricted coordinates."""

import json

import connected
import numpy as np
import recover
from material import OUT
from measure import rel
from pressure import LOAD


def inspect(a, base):
    result = {
        "force": rel(a[:, 0], a[:, 2]),
        "tangent": rel(a[:, 1], a[:, 3]),
        "omit_geometric": rel(a[:, 1] - a[:, 4], a[:, 3]),
        "linear_force": rel(base, a[:, 2]),
        "force_norm": float(np.linalg.norm(a[:, 0])),
        "linear_norm": float(np.linalg.norm(base)),
    }
    if a.shape[1] > 5 and np.any(a[:, 5]):
        result["omit_rotation"] = rel(a[:, 1] - a[:, 5], a[:, 3])
    return result


def work(force, d, total, det, count):
    assert det > 0 and total[0] > 0
    actual = d @ force[:, 0]
    return {
        "energy_J": float(total[0]),
        "work_J": float(actual),
        "error": float(abs(actual - total[1]) / abs(total[1])),
        "det_min": float(det),
        "points": int(count),
    }


def run():
    main = np.zeros((61623, 6))
    u, d = np.load(LOAD / "solution.npz")["q"][:, [4, 0]].T
    count = 0
    total = np.zeros(2)
    det = np.inf
    for row in range(16):
        with np.load(OUT / f"wing{row}.npz") as a:
            main[a["idx"]] += a["load"]
            total += a["total"]
            count += int(a["count"])
            det = min(det, float(a["det"]))
    assert count == 410624
    base = connected.action(u[:61623], np.zeros((16, 12, 12)))
    results = {
        "main": inspect(main, base),
        "beam": inspect(main[:96], base[:96]),
        "shell": inspect(main[96:], base[96:]),
        "wing_work": work(main, d[:61623], total, det, count),
    }
    with np.load(OUT / "tail.npz") as a:
        assert int(a["count"]) == 143360
        results["tail"] = inspect(a["load"], recover.action(u[84051:]))
        results["tail_work"] = work(a["load"], d[84051:], a["total"], a["det"], a["count"])
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
