"""Apply the compact supported PG coordinates and test kinetic power."""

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
import supported
from sparse_wing import compare


def table(work, row, p):
    with np.load(work / f"map{row}.npz") as data:
        first = sum(cells.COUNTS[:p])
        trans = data["transform"][first : first + cells.COUNTS[p]]
        ids = data["ids"] + 12576
    with np.load(work / f"{4 * row + p}.npz") as field:
        keys = field["keys"]
        matrix = field["q"] @ trans
    # cells.pg expects unscaled coefficients of z and z^2/2.
    matrix *= np.array([1.0, 75.0, 11250.0])[keys // 1024 % 3, None]
    return ids, [
        (np.arange(len(ids)), keys[keys // 3072 == k] % 3072, matrix[keys // 3072 == k])
        for k in range(16)
    ]


def run(work, rows=16):
    q = action.states()[: 37728 + 13212]
    velocity = q[:, :3].sum(axis=1)
    acceleration = np.sin(np.arange(1, len(q) + 1))
    acceleration[37728:] = np.sin(np.arange(1, 13213))
    paths = np.stack([q[:, 3], velocity, acceleration], axis=1)
    actions = np.zeros((len(q), 12))
    chain = mass.frames(1)
    weight = energy = work_value = seconds = checks = 0.0
    det = np.inf
    direct_power = np.zeros(3)
    expected = {}
    touched = np.zeros(len(q), dtype=bool)
    left, log = pullback.element.interpolate(chain)
    for row in range(rows):
        tic = perf_counter()
        times = cells.timeline(row)
        base = left[:, :, row : row + 1]
        twist = log[:, :, row : row + 1]
        pose = pullback.element.pose(base, twist, times)
        jet = tuple(
            np.broadcast_to(v, (*v.shape[:2], 16, *v.shape[3:]))
            for v in (pose, pullback.product(pose, twist[:, :, :, None]))
        )
        seconds += perf_counter() - tic
        tic = perf_counter()
        poses = reference.paths(chain, q, times)
        coupled = supported.finite(chain, row, times, paths.reshape(-1, 3, 3))
        checks += perf_counter() - tic
        for p in range(4):
            tic = perf_counter()
            pg, coeff = table(work, row, p)
            for i, j, g in cells.regions(row, p, times):
                m = pullback.material(g)
                z, a = cells.auxiliary(g)
                _, b = cells.pg(g, p, i, j, coeff[4 * i + j])
                g.shape = np.concatenate((a, b), axis=2)
                beam = mesh.blocks(*g.sector)
                dofs = (3 * np.r_[beam[beam < 32], z, pg][:, None] + np.arange(3)).ravel()
                touched[dofs] = True
                u = q[dofs]
                y, e, w, d, _ = action.apply(g, m, jet, u)
                actions[dofs] += y
                energy += e
                work_value += w
                det = min(det, d)
                weight += m.vol.sum() * 1600
                seconds += perf_counter() - tic
                tic = perf_counter()
                for name, value in reference.check(g, m, u, poses).items():
                    expected[name] = expected.get(name, 0) + value
                offset = 6 if row == 0 else 12
                aux = np.einsum("nrs,sij->jnir", g.shape, paths[dofs[offset:]].reshape(-1, 3, 3))
                direct_power += supported.evaluate(g, m, coupled, aux)
                checks += perf_counter() - tic
                tic = perf_counter()
        print(row, seconds, checks, file=sys.stderr, flush=True)
    actual = action.projected(q, actions, energy, work_value)
    errors, negative = compare(actual, expected)
    negative["bias"] = abs(expected["bias"]) / (1e-9 + 1e-5 * abs(expected["bias"]))
    inertia = acceleration @ actions[:, :3].sum(axis=1) + velocity @ actions[:, 8]
    power = np.array([inertia, velocity @ actions[:, 6], velocity @ actions[:, 7]])
    ratio = abs(power - direct_power) / (1e-9 + 1e-5 * abs(direct_power))
    delta = abs(weight / mass.REFERENCE - 1)
    count = int(np.sum(touched))
    verified = (
        count == 50892
        and delta <= 1e-8
        and det > 0
        and max(ratio) <= 1
        and all(np.max(v) <= 1 for v in errors.values())
    )
    return {
        "count": count,
        "pg": int(np.sum(touched[37728:])),
        "weight": weight,
        "relative_mass": delta,
        "det": det,
        "seconds": seconds,
        "comparison_seconds": checks,
        "projected": actual,
        "reference": expected,
        "ratios": errors,
        "omitted": negative,
        "power": power,
        "direct_power": direct_power,
        "power_ratio": ratio,
        "verified": bool(verified),
        "detected": bool(all(np.min(v) > 1 for v in negative.values())),
    }


if __name__ == "__main__":
    result = run(Path(sys.argv[1]))
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not (result["verified"] and result["detected"]))
