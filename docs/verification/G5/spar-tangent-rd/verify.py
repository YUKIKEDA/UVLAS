"""Complete assembly of both work derivatives across the 16 welded intervals."""

import json

import numpy as np
from direct import differences, direct
from element import PAIRS, external, internal, interpolate, quadrature, surface, volume
from mass import frames


def assemble(value, first, second):
    tangent = np.zeros((102, 102))
    gradient = np.zeros(102)
    for i in range(16):
        local = slice(6 * i, 6 * i + 12)
        gradient[local] += first[:12, i]
        diag = second[:12, i]
        block = np.diag(diag)
        block[PAIRS] = (second[12:, i] - diag[PAIRS[0]] - diag[PAIRS[1]]) / 2
        block[PAIRS[::-1]] = block[PAIRS]
        tangent[local, local] += block
    return [value.sum(), gradient, tangent]


def peak(x):
    return float(np.max(abs(x)))


def summary(rows):
    return [[peak(x) for x in data] for data in rows]


def comparison(state, lhs, rhs, tol):
    def measure(i, j, a, b):
        at = 1e-7 if not state and i == 0 and j == 1 else 1e-10
        if not state and i == 0 and j < 2:
            return max(peak(a), peak(b)) / at
        return peak(a - b) / (at + tol * peak(b))

    return [
        [measure(i, j, a, b) for j, (a, b) in enumerate(zip(row, other, strict=True))]
        for i, (row, other) in enumerate(zip(lhs, rhs, strict=True))
    ]


def analytic(chain, order):
    left, log = interpolate(chain)
    g = quadrature(order, False)
    material = volume(g)
    face = surface(quadrature(order, True))
    elastic = internal(log, material)
    load = external(left, log, g.tspan, face)
    full = [assemble(*elastic[:3]), assemble(*load)]
    frozen = [assemble(elastic[0], elastic[1], elastic[3]), assemble(load[0], load[1], load[2] * 0)]
    return full, frozen, elastic[-1], (g.tspan, material, face)


def check(state):
    chain = frames(state)
    low, _, det0, _ = analytic(chain, (8, 8, 2))
    high, wrong, det1, data = analytic(chain, (12, 12, 3))
    quadrature_error = comparison(state, low, high, 1e-7)
    all_steps = [direct(chain, *data, h * 0.0005) for h in (-4, -2, -1, 0, 1, 2, 4)]
    diff = []
    negative = []
    for step in (2, 1):
        rows = [all_steps[index] for index in ((0, 1, 3, 5, 6) if step == 2 else (1, 2, 3, 4, 5))]
        ref = [assemble(*d) for d in differences(rows, step * 0.0005)]
        diff.append(comparison(state, high, ref, 1e-6))
        negative.append([x[-1] for x in comparison(state, wrong, ref, 1e-6)])
    passed = min(det0, det1) > 0 and np.max(quadrature_error) <= 1 and np.max(diff) <= 1
    return {
        "state": state,
        "minimum_determinant": min(det0, det1),
        "magnitude": summary(high),
        "quadrature": quadrature_error,
        "difference": diff,
        "negative": negative,
        "passed": bool(passed and (not state or np.min(negative) > 1)),
    }


if __name__ == "__main__":
    results = [check(i) for i in (0, 1)]
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(not all(r["passed"] for r in results))
