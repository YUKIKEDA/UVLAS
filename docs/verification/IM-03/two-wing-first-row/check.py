"""Rebuild the first transient two-wing operator by integrated vortex rings."""

import json
import runpy
import sys
from copy import deepcopy
from pathlib import Path

import numpy as np

base = Path(sys.argv[1]) / "docs/verification/IM-03"
source = (
    Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).with_name("first.json")
)
data = json.loads(source.read_bytes())
previous = json.loads((base / "two-wing-start/stage.json").read_bytes())
ref = runpy.run_path(str(base / "vmulti-harmonic-v1/reference.py"))
grids, points, normals, _, _ = ref["received_context"](0, 2, 8)
old = np.array([wing[-1] + [5 / 16, 0, 0] for wing in grids])
grids[0][:, :, 2] += 1 / 1024
points[:16, 2] += 1 / 1024
now = np.array([wing[-1] for wing in grids])


def matrix(corners):
    return ref["ring_projection"](points, normals, corners, 1e-5)


bound = matrix(np.concatenate([ref["quads"](wing) for wing in grids]))


def ring(t):
    front = now + t * (old - now)
    return matrix(
        np.concatenate(
            [
                ref["quads"](np.stack([start, end]))
                for start, end in zip(front, old, strict=True)
            ]
        )
    )


columns = np.r_[8:16, 24:32]
g0 = np.array(previous["gamma"])[:, :2].sum(axis=1)[columns]
rhs = np.r_[np.full(16, 1 / 16), np.zeros(16)]


def rebuild(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    rear = sum(
        weight / 2 * ring((node + 1) / 2)
        for node, weight in zip(nodes, weights, strict=True)
    )
    op = bound.copy()
    op[:, columns] += ring(0) - rear
    return op, rhs - rear @ g0


op, b = rebuild(48)
expected = np.linalg.solve(op, b)
small = np.linalg.solve(*rebuild(24))


def check(stage):
    assert {k: stage[k] for k in previous} == previous
    assert len(stage["released"]) == 16
    assert len({face["id"] for face in stage["released"]}) == 16
    points_by_birth = {}
    for i, face in enumerate(stage["released"]):
        wing, span = divmod(i, 8)
        assert face["history_id"] == 1000 + i
        assert face["time_s"] == 0 and face["row"] == columns[i] and face["sign"] == 1
        assert len(face["ends"]) == 2
        for k, vertex in enumerate(face["ends"]):
            anchor = 36 * wing + 19 + span + k
            assert vertex["anchor"] == anchor and vertex["epoch"] == 1
            assert vertex["point"] == anchor + 9
            np.testing.assert_allclose(
                vertex["xyz"], old[wing, span + k], rtol=0, atol=1e-13
            )
            key = anchor, vertex["epoch"]
            assert points_by_birth.setdefault(key, vertex) == vertex
    assert (
        len(points_by_birth)
        == len({p["point"] for p in points_by_birth.values()})
        == 18
    )
    first = np.asarray(stage["first"])
    assert first.shape == (32, 3) and np.isfinite(first).all()
    assert np.all((first[:, 2] >= 0) & (first[:, 2] < 1e-11))
    g = first[:, :2].sum(axis=1)
    assert max(abs(expected - small)) < 1e-12
    assert max(abs(expected - g)) < 1e-12
    assert max(abs(op @ g - b)) < 1e-12
    return {
        "max_delta_24_48_m2_s": max(abs(expected - small)),
        "max_gamma_error_m2_s": max(abs(expected - g)),
        "max_residual_m_s": max(abs(op @ g - b)),
        "max_native_bound_m_s": max(first[:, 2]),
        "max_omitted_wake_residual_m_s": max(abs(bound @ g - rhs)),
        "max_wrong_history_residual_m_s": max(abs(op @ g - rhs)),
    }


metrics = check(data)
for mode in ("epoch", "shared", "orientation", "history", "circulation"):
    broken = deepcopy(data)
    facet = broken["released"][4]
    if mode == "epoch":
        facet["ends"][0]["epoch"] += 1
    elif mode == "shared":
        facet["ends"][0]["point"] += 1
    elif mode == "orientation":
        facet["ends"].reverse()
    elif mode == "history":
        facet["history_id"] += 8
    else:
        broken["first"] = broken["gamma"]
    try:
        check(broken)
    except AssertionError:
        continue
    raise RuntimeError(f"undetected: {mode}")
assert (
    min(
        metrics["max_omitted_wake_residual_m_s"],
        metrics["max_wrong_history_residual_m_s"],
    )
    > 1e-5
)
print(json.dumps(metrics, indent=2))
