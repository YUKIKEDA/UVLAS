"""Compare integrated loads and solve both independent structural blocks."""

import json
from time import perf_counter

import frontal
import numpy as np
import recover
from combine import page, spans
from measure import rel
from scipy.linalg import solve_triangular
from surface_load import ACC, OUT
from vertical_weight import combine
from wing_mass import D, H, L, cross, dot, point, rule, skin


def reference(aft):
    q = list(rule(20))
    span, half = (D(".5"), D(".0003")) if aft else (L, H)
    f = np.zeros((3, 3))
    f[2, 0] = float(skin(q, aft)[0]) * ACC
    for t, w in q:
        y = t * span
        c = D(".16") - D(".096") * y if aft else D(".4") - y / 6
        for r, v in q:
            _, a, b, _ = point(r * c, y, half, aft)
            n = cross(a, b)
            weight = 10 * w * v * span * c
            f[2, 1] += float(dot(n, n).sqrt() * weight)
            f[:, 2] -= np.array([float(x * weight) for x in n])
    return f


def produce(n, aft):
    if aft:
        with np.load(OUT / f"tail{n}.npz") as src:
            return src["load"], src["total"]
    load = np.zeros((84051, 4), dtype=np.longdouble)
    total = np.zeros((3, 4), dtype=np.longdouble)
    for row in range(16):
        with np.load(OUT / f"wing{row}-{n}.npz") as src:
            load[src["idx"]] += src["load"]
            total += src["total"]
    return load, total


def inspect(aft):
    first, t = produce(16, aft)
    second, _ = produce(18, aft)
    refs = reference(aft)
    rec = {
        "loads": [rel(first[:, i], second[:, i]) for i in range(3)],
        "resultants": [rel(t[:, i], refs[:, i]) for i in range(3)],
        "forces_N": t[:, :3].T.astype(float).tolist(),
        "lower": rel(first[:, 3], first[:, 1]),
        "reverse": rel(-first[:, 2], first[:, 2]),
    }
    return first[:, :3], rec


def solve_main(f):
    x = f.astype(float)
    for row in reversed(range(16)):
        ids, d = frontal.record(row)
        c = np.load(frontal.OUT / f"chol{row}.npy", mmap_mode="r")
        x[ids[:d]] = solve_triangular(c, x[ids[:d]], lower=True)
        for sl in spans(len(ids) - d):
            b = page(frontal.OUT / f"live{row}.bin", len(ids), slice(sl.start + d, sl.stop + d))
            x[ids[d:][sl]] -= b[:, :d] @ x[ids[:d]]
        del c
    for row in range(16):
        frontal.back(row, x)
    return x


def run():
    wing, w = inspect(False)
    aft, t = inspect(True)
    vertical, web, spar = combine()
    wing[:, 0] += vertical
    f = np.vstack([wing, aft])
    rhs = np.column_stack([f, f[:, 1:] + f[:, :1]])
    assert rhs.shape == (98937, 5)
    report = {"wing": w, "tail": t, "web_ribs_N": web, "spar_N": spar}
    weight = web + spar + w["forces_N"][0][2] + t["forces_N"][0][2]
    report.update(weight_N=weight, weight_error=abs(weight / (1.087608045300395 * ACC) - 1))
    start = perf_counter()
    x = solve_main(rhs[:84051])
    report["main_s"] = perf_counter() - start
    y = recover.solve(*recover.factor(), rhs[84051:].astype(float))
    q = np.vstack([x, y])
    load = np.vstack([frontal.action(x), recover.action(y)])
    np.savez(OUT / "solution.npz", q=q, rhs=rhs, load=load)
    for key, sl in (("main", slice(0, 84051)), ("aft", slice(84051, None)), ("all", slice(None))):
        report[key] = {
            "relative_residual": [rel(load[sl, i], rhs[sl, i]) for i in range(5)],
            "combination": [rel(q[sl, 0] + q[sl, i], q[sl, i + 2]) for i in (1, 2)],
            "work_J": np.sum(rhs[sl] * q[sl], axis=0).astype(float).tolist(),
        }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
