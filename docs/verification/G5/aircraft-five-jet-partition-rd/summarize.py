"""Compare each family, retaining the initial aircraft response outside verticals."""

import json
import os
import sys
from pathlib import Path

import numpy as np
from aircraft import compare
from combined import check, plates
from pieces import OUT


def family(ribs, n):
    parts = range(17, 21) if ribs else range(1 if n == 16 else 2)
    records = []
    panels = []
    loads = np.zeros(84051)
    work = 0.0
    probes = np.zeros(2)
    points = 0
    u = None
    for first in parts:
        key = f"{n}-{first}"
        records.extend(json.loads((OUT / f"{key}.json").read_text()))
        with np.load(OUT / f"{key}.npz") as group:
            if u is None:
                u = group["u"]
            assert np.array_equal(group["u"], u)
            panels.extend(group["panels"])
            loads += group["loads"][int(n == 18)]
            work += group["work"][int(n == 18)]
            probes = np.maximum(probes, group["errors"])
            points += int(group["points"])
    assert sorted(panels) == list(range(17, 44) if ribs else range(17))
    pieces = sum(r["pieces"] for r in records)
    assert points == pieces * 4 * n * n * (n - 9)
    info = {
        "pieces": pieces,
        "points": points,
        "mass_kg": sum(r["mass"] for r in records),
        "gradient": probes.tolist(),
    }
    return u, loads, work, info


def totals(ribs):
    u, a, x, s = family(ribs, 16)
    v, b, y, t = family(ribs, 18)
    assert np.array_equal(u, v)
    f = np.stack([a, b])
    work = np.array([x, y])
    output = check(u, f, work)
    output["orders"] = [s, t]
    return u, f, work, output


def join():
    u, web, ww, first = totals(False)
    v, rib, rw, second = totals(True)
    assert np.array_equal(u, v)
    g = web + rib
    energy = ww + rw
    vertical = check(u, g, energy)
    loads = g.astype(np.longdouble)
    outer, value = plates(u)
    loads[:, :61623] += outer
    main = check(u, loads, energy + value)
    full = []
    work = []
    for i, n in enumerate([16, 18]):
        with np.load(Path(os.environ["JET_TAIL"]) / f"tail{n}.npz") as tail:
            inc = np.r_[u, tail["u"]]
            full.append(np.r_[loads[i], tail["load"]])
            work.append(tail["work"] + energy[i] + value[i])
    assert len(inc) == 98937
    aircraft = compare(inc, np.stack(full), np.array(work))
    mass = [
        a["mass_kg"] + b["mass_kg"] for a, b in zip(first["orders"], second["orders"], strict=True)
    ]
    delta = max(abs(m / 0.10494637345693472 - 1) for m in mass)
    tail_ok = json.loads(Path("../aircraft-five-jet-tail-rd/whole.json").read_text())["tail"][
        "passed"
    ]
    passed = (
        tail_ok
        and delta <= 1e-8
        and all(r["passed"] for r in (first, second, vertical, main, aircraft))
    )
    return {
        "web": first,
        "ribs": second,
        "mass": mass,
        "mass_error": delta,
        "vertical": vertical,
        "main": main,
        "aircraft": aircraft,
        "passed": passed,
    }


if __name__ == "__main__":
    print(
        json.dumps(
            totals(False)[-1] if sys.argv[-1] == "web" else join(), indent=2, allow_nan=False
        )
    )
