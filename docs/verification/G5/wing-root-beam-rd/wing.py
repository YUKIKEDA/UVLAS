"""Assemble beam and skin actions at shared nodes before the support transform."""

import json
import sys
from pathlib import Path

import action
import blend
import cells
import mass
import mesh
import numpy as np
import pullback
from applied import table
from nodal import assess
from sparse_wing import compare


def run(work, out, casepath, exe):
    beam, columns = assess(casepath, exe)
    old = json.loads(Path("../wing-root-action-rd/action.json").read_text())
    assert old["verified"] and old["detected"]
    q = action.states()[: 37728 + 13212]
    with np.load(out / "transform.npz") as data:
        active, keep = data["ids"], data["keep"]

    def reduce_dofs(array):
        values = array.reshape(16980, -1)
        free = np.ones(len(values), bool)
        free[active] = False
        free[mesh.MISSING] = False
        return np.concatenate((values[free], keep.T @ values[active])).reshape(50691, -1)

    def project(array):
        values = array.reshape(16980, -1)
        values[active] = keep @ (keep.T @ values[active])
        values[mesh.MISSING] = 0

    raw = q.copy()
    project(q)
    acceleration = np.sin(np.arange(1, len(q) + 1))
    acceleration[37728:] = np.sin(np.arange(1, 13213))
    actions = np.zeros((len(q), 12))
    chain = mass.frames(1)
    weight = energy = work_value = 0.0
    det = np.inf
    touched = np.zeros(len(q), dtype=bool)
    left, log = pullback.element.interpolate(chain)
    for row in range(16):
        times = cells.timeline(row)
        base = left[:, :, row : row + 1]
        twist = log[:, :, row : row + 1]
        pose = pullback.element.pose(base, twist, times)
        jet = tuple(
            np.broadcast_to(v, (*v.shape[:2], 16, *v.shape[3:]))
            for v in (pose, pullback.product(pose, twist[:, :, :, None]))
        )
        for p in range(4):
            pg, coeff = table(work, row, p)
            for i, j, g in cells.regions(row, p, times):
                m = pullback.material(g)
                z, a = cells.auxiliary(g)
                _, b = cells.pg(g, p, i, j, coeff[4 * i + j])
                g.shape = np.concatenate((a, b), axis=2)
                beam_ids = mesh.blocks(*g.sector)
                dofs = (3 * np.r_[beam_ids[beam_ids < 32], z, pg][:, None] + np.arange(3)).ravel()
                touched[dofs] = True
                u = q[dofs]
                y, e, w, d, _ = blend.apply(g, m, jet, u)
                actions[dofs] += y
                energy += e
                work_value += w
                det = min(det, d)
                weight += m.vol.sum() * 1600
    # Check the exact input and gather before adding the beam.
    states = reduce_dofs(raw)
    only = action.projected(states, reduce_dofs(actions), energy, work_value)
    same = all(np.array_equal(x, old["projected"][k]) for k, x in only.items())
    old_projection = {k: np.asarray(x) for k, x in old["projected"].items()}
    skin_ratios, _ = compare(only, old_projection)
    skin_error = {k: np.max(abs(old_projection[k] - x)) for k, x in only.items()}
    skin_peak = max(np.max(x) for x in skin_ratios.values())
    force, tangent, momentum, _, bias = columns.T
    actions[:96, 6] += force
    actions[:96, 3] += tangent
    actions[:96, 0] += momentum
    actions[:96, 8] += bias
    actions = reduce_dofs(actions)
    actual = action.projected(states, actions, energy + beam["projected"][0], work_value)
    velocity = states[:, :3].sum(axis=1)
    acc = reduce_dofs(acceleration).ravel()
    kinetic = acc @ actions[:, :3].sum(axis=1) + velocity @ actions[:, 8]
    power = np.array([kinetic, velocity @ actions[:, 6], velocity @ actions[:, 7]])
    expected = {k: np.asarray(x) for k, x in old["reference"].items()}
    e, f, k, m, b, w, _ = beam["direct"]
    expected["energy"] += e
    expected["internal"][0] += f
    expected["tangent"][0, 0] += k
    expected["mass"][0, 0] += m
    expected["bias"][0] += b
    direct = np.array(old["direct_power"]) + np.array([w, f, 0.0])
    errors, _ = compare(actual, expected)
    omitted, _ = compare(only, expected)
    negative = {k: omitted[k].flat[0] for k in ("mass", "tangent", "bias")}
    ratio = abs(power - direct) / (1e-9 + 1e-5 * abs(direct))
    verified = bool(
        beam["passed"]
        and skin_peak <= 1
        and len(states) == 50691
        and np.sum(touched) == 50892
        and np.isclose(weight, mass.REFERENCE, rtol=1e-8, atol=0)
        and det > 0
        and np.max(ratio) <= 1
        and all(np.max(x) <= 1 for x in errors.values())
        and min(negative.values()) > 1
    )
    return {
        "count": len(states),
        "beam": beam,
        "skin_bit_equal": same,
        "skin_max_delta": skin_error,
        "skin_max_ratio": skin_peak,
        "combined_kg": weight + beam["mass"],
        "projected": actual,
        "reference": expected,
        "ratios": errors,
        "power": power,
        "direct_power": direct,
        "power_ratios": ratio,
        "beam_omitted": negative,
        "verified": verified,
    }


if __name__ == "__main__":
    result = run(*map(Path, sys.argv[1:]))
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not result["verified"])
