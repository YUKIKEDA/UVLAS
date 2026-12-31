"""Compare the follower change and tangent at the loaded configuration."""

import json

import numpy as np
from measure import rel
from pressure import LOAD, OUT


def inspect(a, ref):
    result = {
        "base": rel(a[:, 0], ref[:, 2]),
        "change": rel(a[:, 1], a[:, 0]),
        "pressure": rel(a[:, 1], a[:, 3]),
        "tangent": rel(a[:, 2], a[:, 4]),
        "omit_area": rel(a[:, 6], a[:, 4]),
        "omit_rotation": rel(a[:, 2] - a[:, 6], a[:, 4]),
        "dead_change": rel(a[:, 5], ref[:, 1]),
        "dead_tangent_norm": float(np.linalg.norm(a[:, 7])),
    }
    if np.any(a[:, 8]):
        result["dead_tangent"] = rel(a[:, 7], a[:, 8])
    else:
        assert not np.any(a[:, 7])
    return result


def run():
    main = np.zeros((61623, 9))
    ref = np.zeros((61623, 4), dtype=np.longdouble)
    forces = np.zeros((3, 6))
    for row in range(16):
        with np.load(OUT / f"wing{row}.npz") as a, np.load(LOAD / f"wing{row}-16.npz") as b:
            assert np.array_equal(a["idx"], b["idx"])
            main[a["idx"]] += a["out"]
            ref[b["idx"]] += b["load"]
            forces += a["total"]
    report = {
        "main": inspect(main, ref),
        "beam": inspect(main[:96], ref[:96]),
        "shell": inspect(main[96:], ref[96:]),
        "wing_forces_N": forces.T.tolist(),
    }
    with np.load(OUT / "tail.npz") as a, np.load(LOAD / "tail16.npz") as b:
        report["tail"] = inspect(a["out"], b["load"])
        report["tail_forces_N"] = a["total"].T.tolist()
        report["full"] = inspect(np.vstack([main, a["out"]]), np.vstack([ref, b["load"]]))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
