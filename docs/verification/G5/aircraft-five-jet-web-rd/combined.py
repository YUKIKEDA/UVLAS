"""Collect skin, spar and web reference loads by their common independent indices."""

import json
import os
from functools import partial
from pathlib import Path

import assembled
import numpy as np
from logarithm import precise
from web_action import OUT, rel


def plates(u):
    model = json.loads((Path(os.environ["BUILD"]) / "plate-inputs/five/box.json").read_text())[
        "model"
    ]
    beams = sorted(model["beams"], key=lambda x: int(x["id"]))
    nodes = np.tile(np.eye(4), (17, 1, 1))
    for i, node in enumerate([b["nodes"][0] for b in beams] + [beams[-1]["nodes"][1]]):
        nodes[i, :3, 3] = node["origin"]
        nodes[i, :3, :3] = node["rotation"]
    lengths = [b["coordinate"]["length"] for b in beams]
    section = beams[0]["section"]
    v = u[:96]
    actual = assembled.assemble(assembled.cpp(nodes, lengths, section)) @ v
    blocks, work, _ = assembled.reference(
        nodes, lengths, section, v, partial(precise, vector=False)
    )
    expected = assembled.assemble(blocks) @ v
    a, x = assembled.skin(16)
    b, y = assembled.skin(18)
    a[:96] += actual
    b[:96] += expected
    return np.stack([a, b]), np.array([x + v @ actual, y + work])


def check(u, loads, work):
    a, b = loads
    errors = {
        "beam": rel(a[:96], b[:96]),
        "skin": rel(a[96:61623], b[96:61623]),
        "vertical": rel(a[61623:], b[61623:]),
        "all": rel(a, b),
        "energy": float(abs(work[0] / work[1] - 1)),
        "work": float(max(abs(loads @ u / work - 1))),
    }
    return {
        "energy_J": [float(x / 2) for x in work],
        "errors": errors,
        "passed": max(errors.values()) <= 1e-12,
    }


def summary():
    with np.load(OUT / "pilot.npz") as pilot:
        u = pilot["u"]
        initial = check(u, pilot["loads"], pilot["work"])
        start = pilot["errors"].tolist()
    assert len(u) == 84051
    panels = []
    tests = points = 0
    work = np.zeros(2)
    loads = np.zeros((2, len(u)))
    errors = np.zeros(2)
    for k in range(4):
        with np.load(OUT / f"{k}.npz") as group:
            assert np.array_equal(u, group["u"])
            panels.extend(group["panels"])
            work += group["work"]
            loads += group["loads"]
            errors = np.maximum(errors, group["errors"])
            tests += int(group["tests"])
            points += int(group["points"])
    assert sorted(panels) == list(range(44))
    members = check(u, loads, work)
    outer, value = plates(u)
    full = loads.astype(np.longdouble)
    full[:, :61623] += outer
    total = check(u, full, work + value)
    omitted = rel(np.r_[outer[0], np.zeros(22428)], full[1])
    passed = (
        max(*start, *errors) <= 1e-12
        and all(x["passed"] for x in [initial, members, total])
        and omitted > 1e-12
    )
    np.savez(OUT / "main.npz", u=u, loads=full, work=work + value)
    print(
        json.dumps(
            {
                "pilot": initial,
                "pilot_gradients": start,
                "points": points,
                "tests": tests,
                "gradients": errors.tolist(),
                "web_and_ribs": members,
                "main_wing": total,
                "omitted": omitted,
                "passed": bool(passed),
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    summary()
