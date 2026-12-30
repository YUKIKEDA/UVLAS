"""Recover the assembled work forms by an independent nodal selection matrix."""

import json

import numpy as np
from direct import differences, direct
from element import DIRECTIONS
from mass import frames
from verify import analytic, comparison, peak, summary


def recover(value, first, second):
    directions = DIRECTIONS.reshape(-1, 12) / np.tile([0.075] * 3 + [1] * 3, 2)
    i, j = np.triu_indices(12)
    system = directions[:, i] * directions[:, j] * np.where(i == j, 1, 2)
    local = np.linalg.solve(system, second).T
    hessian = np.zeros((16, 12, 12))
    hessian[:, i, j] = local
    hessian[:, j, i] = local
    gradient = np.linalg.lstsq(directions, first, rcond=None)[0].T
    nodes = np.arange(17)
    pairs = np.column_stack([nodes[:-1], nodes[1:]])
    indices = (6 * pairs[:, :, None] + np.arange(6)).reshape(16, 12)
    gather = np.eye(102)[indices]
    return [
        value.sum(),
        np.einsum("eji,ej->i", gather, gradient),
        np.sum(np.swapaxes(gather, 1, 2) @ hessian @ gather, axis=0),
    ]


def extrapolate(a, b):
    return [
        [(16 * y - x) / 15 for x, y in zip(row, other, strict=True)]
        for row, other in zip(a, b, strict=True)
    ]


def diagnose(state):
    chain = frames(state)
    high, wrong, _, data = analytic(chain, (12, 12, 3))
    samples = {j: direct(chain, *data, j * 0.00025) for j in (-8, -4, -2, -1, 0, 1, 2, 4, 8)}
    raw = []
    for j in (4, 2, 1):
        data = [samples[j * k] for k in (-2, -1, 0, 1, 2)]
        raw.append([recover(*d) for d in differences(data, j * 0.00025)])
    estimates = [*raw, extrapolate(*raw[:2]), extrapolate(*raw[1:])]
    ratios = [comparison(state, high, r, 1e-6) for r in estimates]
    negatives = [[x[-1] for x in comparison(state, wrong, r, 1e-6)] for r in estimates]
    residuals = [peak(r[0][1]) for r in estimates]
    ratio = residuals[0] / residuals[1] if not state else None
    passed = np.max(ratios[2:]) <= 1 and (np.min(negatives[2:]) > 1 if state else 12 <= ratio <= 20)
    return {
        "state": state,
        "magnitude": summary(high),
        "force": residuals,
        "ratio": ratio,
        "difference": ratios,
        "negative": negatives,
        "passed": bool(passed),
    }


if __name__ == "__main__":
    results = [diagnose(i) for i in (0, 1)]
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(not all(r["passed"] for r in results))
