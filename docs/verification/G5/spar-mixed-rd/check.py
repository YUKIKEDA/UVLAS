"""Compare six matrix blocks and three force blocks on a shared wing."""

import json
import sys

import numpy as np
from analytic import analytic, matrices
from fields import ACC, IDS, indices, sections
from mass import frames
from numpy.polynomial.legendre import leggauss
from points import compare, motions

GROUPS = {"B": IDS[:, :6].ravel(), "P": IDS[:, 6:9].ravel(), "Z": IDS[:, 9:].ravel()}


def append(dest, source, ids):
    for key, value in source.items():
        n = np.ndim(value)
        if key not in dest:
            dest[key] = np.zeros((306,) * n)
        dest[key][np.ix_(*([ids] * n))] += value


def run(order, direct):
    chain = frames(1)
    t = (1 + leggauss(order[0])[0]) / 2
    jet = matrices(chain, t)
    poses = motions(chain, t) if direct else None
    all_values = {}
    ref = {}
    det = 1.0
    for i in range(16):
        g = sections(i, order)
        values, minimum = analytic(i, g, jet)
        det = min(det, minimum)
        append(all_values, values, indices(i))
        if direct:
            append(ref, compare(i, g, poses), indices(i))
        print(order, i, det, file=sys.stderr, flush=True)
    return all_values, ref, det


def blocks(x):
    if x.ndim == 0:
        yield "all", x
    elif x.ndim == 1:
        for a, i in GROUPS.items():
            yield a, x[i]
    else:
        for a, i in GROUPS.items():
            for b, j in GROUPS.items():
                if a <= b:
                    yield a + b, x[np.ix_(i, j)]


def peak(x):
    return float(np.max(np.abs(x)))


def errors(a, b, tol):
    result = {}
    for key, item in a.items():
        out = result[key] = {}
        expected = dict(blocks(b[key]))
        for label, x in blocks(item):
            y = expected[label]
            floor = 1e-7 if key == "load_tangent" and label != "BB" else 1e-9
            out[label] = peak(x - y) / (floor + tol * peak(y))
    return result


def main():
    low, _, d0 = run((6, 6, 2), False)
    high, ref, d1 = run((8, 8, 3), True)
    q = errors(low, high, 1e-6)
    independent = errors(high, ref, 1e-5)
    ratios = [x for group in [q, independent] for row in group.values() for x in row.values()]
    wrong = errors(
        {"mass": high["mass"] * 0, "tangent": high["tangent"] * 0, "inertia": high["mass"] @ ACC},
        ref,
        1e-5,
    )
    negative = {
        k: {label: x for label, x in v.items() if len(label) == 1 or label[0] != label[1]}
        for k, v in wrong.items()
    }
    mass = high["mass"]
    scale = np.sqrt(np.diag(mass))
    normalized = mass / np.outer(scale, scale)
    np.linalg.cholesky(normalized)
    passed = (
        min(d0, d1) > 0
        and max(ratios) <= 1
        and min(x for v in negative.values() for x in v.values()) > 1
    )
    return {
        "magnitude": {
            key: {label: peak(x) for label, x in blocks(item)} for key, item in high.items()
        },
        "determinant": min(d0, d1),
        "condition": np.linalg.cond(normalized),
        "quadrature": q,
        "independent": independent,
        "negative": negative,
        "passed": bool(passed),
    }


if __name__ == "__main__":
    result = main()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["passed"])
