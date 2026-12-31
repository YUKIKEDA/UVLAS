"""Compare each attempted step against the integrated force at that configuration."""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

import numpy as np
from measure import rel
from parent_step import OUT, STEP
from polynomial import strip_coeff
from pressure import LOAD
from recover import INSIDE, S, local
from tangent import strip


def gather(pool, worker, args, n):
    f = np.zeros((14886, n))
    det = orientation = np.inf
    for i, (v, d, o, *_) in enumerate(pool.map(worker, [(j, *args) for j in range(7)])):
        f[local(i)] = v[:INSIDE]
        f[:S] += v[INSIDE:]
        det = np.minimum(det, d)
        orientation = np.minimum(orientation, o)
    return f, det, orientation


def choose(r, steps, slope):
    norm = (r * r).sum(axis=0)
    return next(i for i in range(1, len(steps)) if norm[i] <= norm[0] + 2e-4 * steps[i] * slope)


def check(pool, before, after, alpha, g):
    direction = (after - before) / alpha
    steps = np.r_[0.0, 2.0 ** (-np.arange(1 - int(np.log2(alpha))))]
    powers = steps[None, :] ** np.arange(4)[:, None]
    start = perf_counter()
    coeff, det, orientation = gather(pool, strip_coeff, (before, direction, powers), 7)
    internal = coeff[:, :4] @ powers
    pressure = STEP * coeff[:, 4:] @ powers[:3]
    r = internal - pressure - g[:, None]
    a = perf_counter()
    direct = np.zeros_like(r)
    errors = []
    for j, t in enumerate(steps):
        value, d, o = gather(pool, strip, (before + t * direction, False), 2)
        assert min(d, o, det[j], orientation[j]) > 0
        force = value[:, 0]
        load = STEP * value[:, 1]
        direct[:, j] = force - load - g
        errors.append(
            [
                float(t),
                rel(internal[:, j], force),
                rel(pressure[:, j], load),
                rel(r[:, j], direct[:, j]),
                float(abs(det[j] / d - 1)),
                float(abs(orientation[j] / o - 1)),
                rel(r[:, j] - t**3 * coeff[:, 3], direct[:, j]),
            ]
        )
    end = perf_counter()
    slope = float((coeff[:, 1] - STEP * coeff[:, 5]) @ r[:, 0])
    assert slope < 0
    return {
        "cubic_s": a - start,
        "direct_s": end - a,
        "min_det": float(det.min()),
        "min_orientation": float(orientation.min()),
        "original": alpha,
        "direct": float(steps[choose(direct, steps, slope)]),
        "cubic": float(steps[choose(r, steps, slope)]),
        "errors": errors,
    }


def run(pool):
    history = json.loads((OUT / "history.json").read_text())
    g = STEP * np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    first = int(sys.argv[3])
    u = np.load(OUT / ("predict.npy" if first == 0 else f"trial{first - 1}.npy"))
    for step, rec in enumerate(history["steps"][first:], start=first):
        v = np.load(OUT / f"trial{step}.npy")
        print(json.dumps(check(pool, u, v, rec["alpha"], g), allow_nan=False), flush=True)
        u = v


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as executor:
        run(executor)
