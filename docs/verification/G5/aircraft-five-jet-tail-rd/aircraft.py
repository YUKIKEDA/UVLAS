"""Combine both quadrature orders with the corrected main-wing assembly."""

import json

import numpy as np
import order
from combined import check, plates
from crossings import count
from web_action import rel


def compare(u, loads, energy):
    errors = {
        "load": rel(*loads),
        "energy": float(abs(energy[0] / energy[1] - 1)),
        "work": float(max(abs(loads @ u / energy - 1))),
    }
    return {
        "energy_J": [float(x / 2) for x in energy],
        "errors": errors,
        "passed": max(errors.values()) <= 1e-12,
    }


def collect(n):
    with np.load(order.output / f"tail{n}.npz") as tail:
        f = tail["load"]
        t = tail["u"]
        et = tail["work"]
        nt = int(tail["points"])
    panels = []
    u = None
    points = 0
    forces = np.zeros(84051)
    w = 0.0
    probes = np.zeros(2)
    j = int(n == 18)
    for i in range(4):
        with np.load(order.output / f"{n}/{i}.npz") as web:
            if u is None:
                u = web["u"]
            assert np.array_equal(u, web["u"])
            points += int(web["points"])
            panels.extend(web["panels"])
            probes = np.maximum(probes, web["errors"])
            forces += web["loads"][j]
            w += web["work"][j]
    assert sorted(panels) == list(range(44))
    return (
        np.r_[u, t],
        np.r_[forces, f],
        np.array([w, et]),
        {"vertical": points, "tail": nt, "gradient_probes": probes.tolist()},
    )


def run():
    a, x, w, left = collect(16)
    b, y, z, right = collect(18)
    assert np.array_equal(a, b) and len(a) == 98937
    loads = np.stack([x, y]).astype(np.longdouble)
    energy = np.stack([w, z])
    h = 84051
    skin, work = plates(a)
    vertical = check(a[:h], loads[:, :h], energy[:, 0])
    tail = compare(a[h:], loads[:, h:], energy[:, 1])
    loads[:, :61623] += skin
    main = check(a[:h], loads[:, :h], work + energy[:, 0])
    full = compare(a, loads, work + energy.sum(axis=1))
    omit = rel(np.r_[loads[0, :h], np.zeros(len(a) - h)], loads[1])
    passed = all(case["passed"] for case in (vertical, tail, main, full)) and omit > 1e-12
    rows = count()
    names = ["groups", "span", "chord", "auxiliary"]
    counts = {
        key: {item: sum(row[item] for row in rows if row["member"] == key) for item in names}
        for key in ("web", "rib")
    }
    result = {
        "points": [left, right],
        "vertical": vertical,
        "tail": tail,
        "main": main,
        "aircraft": full,
        "omitted_tail": omit,
        "tail_share": float(np.linalg.norm(loads[1, h:]) / np.linalg.norm(loads[1])),
        "passed": passed,
        "crossings": counts,
        "panels": rows,
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
