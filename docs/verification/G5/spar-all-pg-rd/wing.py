"""Integrate the 64 patches with shared sparse rows for the beam and Z."""

import json
import sys
from pathlib import Path
from time import perf_counter

import action
import cells
import mass
import mesh
import numpy as np
import pullback
import reference
from sparse_wing import compare


def measure(stream, rows=16):
    q = action.states()
    actions = np.zeros((len(q), 12))
    chain = mass.frames(1)
    weight = energy = work = 0.0
    det = np.inf
    expected = {}
    durations = {
        "dict_read": 0.0,
        "beam_series": 0.0,
        "geometry": 0.0,
        "shape": 0.0,
        "local": 0.0,
        "apply_inside_local": 0.0,
        "comparison": 0.0,
    }
    regions = 0
    touched = np.zeros(len(q), dtype=bool)
    start = perf_counter()
    origins, logs = pullback.element.interpolate(chain)
    durations["beam_series"] += perf_counter() - start
    for row in range(rows):
        start = perf_counter()
        stations = cells.timeline(row)
        durations["geometry"] += perf_counter() - start
        tick = perf_counter()
        left, log = (v[:, :, row : row + 1] for v in (origins, logs))
        pose = pullback.element.pose(left, log, stations)
        jet = tuple(
            np.broadcast_to(v, (*v.shape[:2], 16, *v.shape[3:]))
            for v in (pose, pullback.product(pose, log[:, :, :, None]))
        )
        durations["beam_series"] += perf_counter() - tick
        tick = perf_counter()
        poses = reference.paths(chain, q, stations)
        durations["comparison"] += perf_counter() - tick
        for p in range(4):
            tick = perf_counter()
            table = cells.panel(stream, cells.COUNTS[p])
            durations["dict_read"] += perf_counter() - tick
            tick = perf_counter()
            for i, j, g in cells.regions(row, p, stations):
                m = pullback.material(g)
                durations["geometry"] += perf_counter() - tick
                tick = perf_counter()
                regions += 1
                z, a = cells.auxiliary(g)
                pg, b = cells.pg(g, p, i, j, table[4 * i + j])
                g.shape = np.concatenate([a, b], axis=2)
                beam = mesh.blocks(*g.sector)
                ids = np.r_[beam[beam < 32], z, pg]
                dofs = (3 * ids[:, None] + np.arange(3)).ravel()
                touched[dofs] = True
                u = q[dofs]
                durations["shape"] += perf_counter() - tick
                tick = perf_counter()
                y, e, w, d, sec = action.apply(g, m, jet, u)
                actions[dofs] += y
                energy += e
                work += w
                det = min(det, d)
                weight += m.vol.sum() * 1600
                durations["apply_inside_local"] += sec
                durations["local"] += perf_counter() - tick
                tick = perf_counter()
                for name, value in reference.check(g, m, u, poses).items():
                    expected[name] = expected.get(name, 0) + value
                durations["comparison"] += perf_counter() - tick
                tick = perf_counter()
        print(row, perf_counter() - start, weight, det, file=sys.stderr, flush=True)
    tic = perf_counter()
    actual = action.projected(q, actions, energy, work)
    durations["projection"] = perf_counter() - tic
    errors, negative = compare(actual, expected)
    negative["bias"] = abs(expected["bias"]) / (1e-9 + 1e-5 * abs(expected["bias"]))
    if rows == 16 and stream.readline():
        raise ValueError("extra columns")
    count = int(np.sum(touched))
    delta = abs(weight / mass.REFERENCE - 1)
    passed = (
        count == 98640
        and delta <= 1e-8
        and det > 0
        and all(np.max(v) <= 1 for v in errors.values())
    )
    detected = all(np.min(v) > 1 for v in negative.values())
    return {
        "rows": rows,
        "regions": regions,
        "volume_points": regions * 24 * cells.N**2,
        "count": count,
        "pg_count": int(np.sum(touched[37728:])),
        "weight": weight,
        "relative_mass": delta,
        "min_det": det,
        "seconds": durations,
        "projected": actual,
        "reference": expected,
        "ratios": errors,
        "omitted": negative,
        "verified": bool(passed),
        "detected": bool(detected),
    }


if __name__ == "__main__":
    with Path(sys.argv[1]).open("rb") as file:
        result = measure(file)
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not (result["verified"] and result["detected"]))
