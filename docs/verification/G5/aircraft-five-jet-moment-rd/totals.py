"""Project the three separated products and assemble the complete aircraft."""

import json
import os
from pathlib import Path

import numpy as np
from aircraft import compare
from combined import check, plates
from interior import OUT, Z
from web_action import rel


def load(n, ribs):
    with np.load(OUT / f"mixed{n}-{ribs}.npz") as a, np.load(OUT / f"inside{n}-{ribs}.npz") as b:
        u = a["u"]
        inside = b["force"].ravel()
        work = np.r_[a["work"], b["work"]]
        loads = (a["external"][0], a["external"][1], a["inner"], inside)
        dot = np.array([u @ loads[0], u @ loads[1], Z.ravel() @ loads[2], Z.ravel() @ loads[3]])
        stats = {
            "points_H": int(a["count"]),
            "points_V": int(b["count"]),
            "mass_H": float(a["mass"]),
            "mass_V": float(b["mass"]),
            "work": work.tolist(),
            "projected": abs(dot / work - 1).tolist(),
            "transpose": float(abs(work[1] / work[2] - 1)),
        }
    return np.r_[u, Z.ravel()], loads, work, stats


def member(ribs):
    u, x, w, first = load(16, ribs)
    v, y, z, second = load(18, ribs)
    assert np.array_equal(u, v)
    forces = np.array([np.r_[a + b, c + d] for a, b, c, d in (x, y)])
    work = np.array([w.sum(), z.sum()])
    result = check(u, forces, work)
    result["orders"] = [first, second]
    result["block_load"] = [rel(a, b) for a, b in zip(x, y, strict=True)]
    result["block_work"] = abs(w / z - 1).tolist()
    result["passed"] = (
        result["passed"]
        and max([max(*s["projected"], s["transpose"]) for s in (first, second)]) <= 1e-12
    )
    return u, forces, work, result


def run():
    u, f, w, web = member(False)
    v, g, z, ribs = member(True)
    assert np.array_equal(u, v)
    masses = [
        web["orders"][i][k] + ribs["orders"][i][k] for k in ("mass_H", "mass_V") for i in range(2)
    ]
    mass_error = max(abs(m / 0.10494637345693472 - 1) for m in masses)
    force = (f + g).astype(np.longdouble)
    work = (w + z).astype(np.longdouble)
    vertical = check(u, force, work)
    base, energy = plates(u)
    force[:, :61623] += base
    work += energy
    main = check(u, force, work)
    total = []
    for i, n in enumerate([16, 18]):
        with np.load(Path(os.environ["JET_TAIL"]) / f"tail{n}.npz") as t:
            full = np.r_[u, t["u"]]
            total.append(np.r_[force[i], t["load"]])
            work[i] += t["work"]
    assert len(full) == 98937
    aircraft = compare(full, np.stack(total), work)
    tail = json.loads(Path("../aircraft-five-jet-tail-rd/whole.json").read_text())["tail"]
    passed = (
        all(t["passed"] for t in (web, ribs, vertical, main, tail, aircraft)) and mass_error <= 1e-8
    )
    print(
        json.dumps(
            {
                "web": web,
                "ribs": ribs,
                "mass": masses,
                "mass_error": mass_error,
                "vertical": vertical,
                "main": main,
                "aircraft": aircraft,
                "passed": passed,
            },
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    run()
