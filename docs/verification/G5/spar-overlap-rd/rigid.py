"""Whole-section rigid motion and force duality with all 102 nodal increments."""

import json
from unittest.mock import patch

import nodes
import numpy as np
from geometry import initialize, mv, tr
from motion import closed
from scipy.spatial.transform import Rotation

Q = Rotation.from_rotvec(np.array([1.0, 2.0, -2.0]) * 1.1 / 3).as_matrix()
SHIFT = np.array([0.3, -0.2, 0.5])
V = np.array([0.4, -0.1, 0.2])
A = np.array([0.1, 0.5, -0.2])
W = np.array([0.6, -0.4, 0.2])
ALPHA = np.array([-0.1, 0.3, 0.2])
FORCE = np.array([3.0, -4.0, 7.0])


def speed(local):
    return V + np.cross(W, local)


def accel(local):
    return A + np.cross(ALPHA, local) + np.cross(W, np.cross(W, local))


def maximum(x):
    return float(np.max(abs(x)))


def evaluate(state):
    row, t, w = np.meshgrid(np.arange(16), nodes.TIMES, np.arange(-2, 3) * 0.001, indexing="ij")
    g = initialize(row.ravel(), t.ravel(), w.ravel())
    x = g.p[:, None, :] + np.linspace(0, 0.001, 9)[None, :, None] * g.n[:, None, :]
    ref, _ = closed(g, np.zeros(3))
    arm = (x - ref[:, None, :3, 3]) @ ref[:, :3, :3]
    current, _ = closed(g, np.full(3, state))
    p0 = arm @ tr(current[:, :3, :3]) + current[:, None, :3, 3]
    # Rigid motion of the actual attachment plus the through-thickness arm.
    centered = (p0 @ Q.T).reshape(16, 4, 45, 3)
    chain = np.concatenate((current.reshape(16, 4, 5, 4, 4)[:, 0, 0], current[-1:]))
    r = Q @ chain[:, :3, :3]
    translation = chain[:, :3, 3] @ Q.T
    chain[:, :3, 3] = translation + SHIFT
    chain[:, :3, :3] = r
    rate = np.column_stack((speed(translation), mv(tr(r), W)))
    second = np.column_stack((accel(translation), mv(tr(r), ALPHA)))
    directions = np.concatenate((nodes.DIRECTIONS[:102], rate[None], second[None]))
    with patch.object(nodes, "DIRECTIONS", directions):
        jets = nodes.expansion(chain)[..., :3, :]
    arms = np.concatenate([arm, np.ones((*arm.shape[:-1], 1))], axis=2).reshape(16, 4, 45, 4)
    pos = arms @ tr(jets[0, 0])
    velocity = arms @ tr(jets[1, -2])
    acceleration = arms @ tr(jets[2, -2] + jets[1, -1])
    nominal = np.stack([w * 0, w, w * 0 + 0.0125, w * 0 + 1], axis=-1)
    reduced = nominal @ tr(jets[0, 0])
    wrong = maximum(reduced - (centered[:, :, ::9] + SHIFT))
    results = {
        "position": maximum(pos - centered - SHIFT),
        "velocity": maximum(velocity - speed(centered)),
        "acceleration": maximum(acceleration - accel(centered)),
    }
    # One unit test load per point. Sum over the nodal forces and body couples,
    # without combining loads from distinct observations.
    pullback = np.einsum("trwie,i->trwe", jets[1, :102], FORCE)
    loads = np.einsum("trwe,rwke->rwkt", pullback, arms).reshape(16, 4, 45, 17, 6)
    force = loads[..., :3]
    moment = np.cross(chain[:, :3, 3], force) + mv(r, loads[..., 3:])
    work = np.sum(loads * rate, axis=(-1, -2))
    results.update(
        force=maximum(force.sum(axis=-2) - FORCE),
        moment=maximum(moment.sum(axis=-2) - np.cross(centered + SHIFT, FORCE)),
        work=maximum(work - speed(centered) @ FORCE),
    )
    return {
        "state": state,
        "errors": results,
        "nominal_gap": wrong,
        "passed": max(results.values()) <= 1e-11 < wrong,
    }


if __name__ == "__main__":
    rows = [evaluate(i) for i in (0, 1)]
    print(json.dumps(rows, indent=2, allow_nan=False))
    raise SystemExit(not all(r["passed"] for r in rows))
