"""Check the entire displacement group at adjacent speeds, including both conjugate pairs."""

import argparse
import sys
from itertools import combinations
from math import factorial

from check_extraction import INPUTS, MANUFACTURED, SPACE, relation
from check_refinement import (
    D,
    Q,
    amplitudes,
    checked_fields,
    mm,
    pair_values,
    read_json,
    require,
    verify_rows,
)


def solve(a, rhs):
    """Exact elimination with positive pivots for a symmetric positive definite Gram."""
    rows = [u + v for u, v in zip(a, rhs, strict=True)]
    n = len(a)
    for k, row in enumerate(rows):
        if row[k] <= 0:
            return None
        pivot = [x / row[k] for x in row]
        for i, other in enumerate(rows):
            if i != k:
                rows[i] = [x - other[k] * y for x, y in zip(other, pivot, strict=True)]
        rows[k] = pivot
    return [row[n:] for row in rows]


def transpose(a):
    return [list(col) for col in zip(*a, strict=True)]


def angle(x, y):
    # One real and one imaginary column per conjugate pair span the same space.
    def block(u, v):
        return mm([row for f in u for row in f[:2]], transpose([row for f in v for row in f[2:]]))

    a, b, c = block(x, x), block(y, y), block(x, y)
    require(
        a == transpose(a) and b == transpose(b) and c == transpose(block(y, x)), "mass symmetry"
    )
    d = solve(a, c)
    require(d is not None and solve(b, c) is not None, "dependent columns")
    projected = mm(transpose(c), d)

    def above(t):
        shifted = [
            [v - t * w for v, w in zip(row, mass, strict=True)]
            for row, mass in zip(projected, b, strict=True)
        ]
        return solve(shifted, [[] for _ in b]) is not None

    high = sum(Q((-1) ** k, factorial(2 * k)) for k in range(21))
    if above(high**2):
        return "within"
    require(not above((high - Q(1, factorial(42))) ** 2), "ambiguous angle")
    return "exceeds"


def fields(roots, origin):
    pairs = [
        (i, j) for i, j in combinations(range(len(roots)), 2) if relation(roots, i, j) == "exact"
    ]
    require(sorted(k for pair in pairs for k in pair) == list(range(len(roots))), "pair coverage")
    return [checked_fields([roots[i], roots[j]], origin)[0] for i, j in pairs]


def inspect(data, manufactured=False):
    ids = (bytes(data["case_digest"]).hex(), bytes(data["si_digest"]).hex())
    inputs = MANUFACTURED if manufactured else (*INPUTS, SPACE)
    require(ids in inputs, "input")
    size = 4 if ids == inputs[1] else 2
    points = data["points"]
    require(
        len(points) == data["generation"] and len(points) in ((2,) if manufactured else (2, 3)),
        "generation",
    )
    require(data["angle"] == "1" and data["step"] == "1/4" and data["mac"] == "0", "policy")
    origin = points[0]["roots"][0]["origins"][0]
    previous = None
    reports = []
    for n, p in enumerate(points):
        roots = p["roots"]
        require(
            len(roots) == size
            and (p["attempt"], p["parent"], p["branch"], p["speed"]) == (n + 1, n, 1, str(n + 6)),
            "trial",
        )
        for r in roots:
            require(
                r["stamp"] == roots[0]["stamp"]
                and r["stamp"][2] == n + 1
                and len(r["vector"]) == 908
                and 0 <= Q(r["residual_upper"]) <= Q("1e-12"),
                "root",
            )
        current = fields(roots, origin)
        if previous is None:
            require("from_parent" not in p, "seed")
        else:
            before = points[n - 1]["roots"]
            (group,) = p["from_parent"]
            verdict = angle(previous, current)
            require(
                group["parent"] == group["current"] == list(range(size))
                and group["angle"] == verdict,
                "group",
            )
            _, expected = pair_values(
                before,
                roots,
                list(map(amplitudes, before)),
                list(map(amplitudes, roots)),
                D("0.25"),
                speed=str(n + 5),
                refinement=False,
                duration=False,
            )
            verify_rows(expected, group["pairs"], refinement=False)
            reports.append((n + 5, n + 6, verdict, len(expected)))
        previous = current
    return reports


if __name__ == "__main__":
    sys.set_int_max_str_digits(11000)
    parser = argparse.ArgumentParser()
    parser.add_argument("archive")
    parser.add_argument("--manufactured", action="store_true")
    args = parser.parse_args()
    print(inspect(read_json(args.archive), args.manufactured))
