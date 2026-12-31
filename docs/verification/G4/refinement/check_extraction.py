"""Verify the locked two-row Arnoldi count, search space or synthetic diagnostic."""

import argparse
import json
import sys
from decimal import localcontext
from itertools import combinations
from math import factorial

from check_refinement import (
    D,
    Q,
    amplitudes,
    atan,
    dec,
    energy,
    pair_values,
    prod,
    read_json,
    require,
    validate_fields,
    verify_rows,
    z,
)

INPUTS = (
    (
        "3625b410b9e7a029ad2aa70b02fa3d5db815dfa047a54f9cec90837009503ba2",
        "b690a2e731ee243676be35b14534ff7df2f40aedad1525ce7d9187f31b5742f8",
    ),
    (
        "6f043db9f450b626b7f13661e1f67f7f173f62c913718dd59ee5d189eb08f482",
        "18dec6fd5a5b64c679b4be82f7ffab155dd924528be084599924bb1fa438e0c2",
    ),
)


def conj(x):
    return x[0], -x[1]


def times(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[0], -x[1]


def relation(roots, i, j):
    a, b = z(roots[i]), z(roots[j])
    values = list(map(z, roots))
    if not a[1] or a != conj(b) or values.count(a) != 1 or values.count(b) != 1:
        return "unconfirmed"
    # Take the ratio at the largest component and apply it to every full
    # history entry. A different phase alone must not break this relation.
    u, v = [[z({"z": e}) for e in roots[k]["vector"]] for k in (i, j)]
    k = max(range(len(u)), key=lambda t: energy(u[t]))
    scale = energy(u[k])
    require(scale and any(map(energy, v)), "empty right direction")
    ratio = tuple(q / scale for q in times(u[k], v[k]))
    if all(times(conj(x), ratio) == y for x, y in zip(u, v, strict=True)):
        return "exact"
    return "multiplier_only"


def adj(a):
    return [[a[1][1], neg(a[0][1])], [neg(a[1][0]), a[0][0]]]


def det(a):
    return plus(times(a[0][0], a[1][1]), neg(times(a[0][1], a[1][0])))


def mm(a, b):
    return [[plus(times(x, s), times(y, t)) for s, t in zip(*b, strict=True)] for x, y in a]


def angle(a, b, c):
    """Largest angle between arbitrary complex two-column bases A and B.

    a=A*MA, b=B*MB, c=A*MB. Squared cosines are roots of
    D x^2 - T x + E, D=det(a)det(b), E=abs(det(c))^2.
    """
    for g in (a, b):
        require(
            g[0][0][1] == g[1][1][1] == 0
            and g[0][0][0] > 0
            and g[1][0] == conj(g[0][1])
            and det(g)[0] > 0,
            "expected independent columns",
        )
    d = det(a)[0] * det(b)[0]
    e = energy(det(c))
    star = [[conj(v) for v in row] for row in zip(*c, strict=True)]
    m = mm(mm(adj(b), star), mm(adj(a), c))
    t, imaginary = plus(m[0][0], m[1][1])
    disc = t * t - 4 * d * e
    require(not imaginary and 0 <= t <= 2 * d and disc >= 0 and d - t + e >= 0, "cosines")

    def below_both(x):
        return 2 * d * x < t and d * x * x - t * x + e > 0

    # Alternating bounds on cos(1)^2. No decimal rounding in the decision.
    high = sum(Q((-1) ** k, factorial(2 * k)) for k in range(21))
    low = high - Q(1, factorial(42))
    if below_both(high * high):
        verdict = "within"
    else:
        require(not below_both(low * low), "angle too close to one radian")
        verdict = "exceeds"
    with localcontext() as ctx:
        ctx.prec = 200
        sin2 = (dec(2 * d - t) + dec(disc).sqrt()) / (2 * dec(d))
        cos2 = 2 * dec(e) / (dec(t) + dec(disc).sqrt()) if t else D(0)
        radians = atan((sin2 / cos2).sqrt()) if cos2 else 2 * atan(D(1))
    return verdict, float(radians)


SPACE = (
    "7d7081b771c7c39c3e1e2b2031991a6cd9119d367eb00d29188c0747726a2516",
    "140d8e937ecce0fe95a55952bdb40d2be83347d7a7ba1916366d728b97b4cca9",
)
MANUFACTURED = (
    (
        "d8a3f0d1460473ec028934770e38ad321c074d41abcdf60cd8c97a4facabb398",
        "d6d16c085adc51b81dc3a56626f1cad18353d3900c0e04ca483432faf08f867d",
    ),
    (
        "b105a571c6980fbdf7dc5a913589bcfada11bc3878b7099b20a5dbf45e3ac5f1",
        "dcb6dc641d363ce085bb839a3dd1d078df8c775ea2bbb3b00d01684ba75a637e",
    ),
)


def inspect(reference, count, *, space=False, manufactured=False):
    require(not (manufactured and space), "unsupported fixture")
    inputs = MANUFACTURED if manufactured else (INPUTS[0], SPACE) if space else INPUTS
    n = 2 if space else 4
    generation = reference["generation"]
    require(generation in ((2,) if manufactured else (1, 2, 3)), "generation")
    speed = str(5 + generation)
    require(reference["environment"] == count["environment"], "environment")
    for data, ids, size in zip((reference, count), inputs, (2, n), strict=True):
        require(
            (bytes(data["case_digest"]).hex(), bytes(data["si_digest"]).hex()) == ids,
            "input digest",
        )
        require(
            data["step"] == "1/4"
            and data["mac"] == "0"
            and data["angle"] == "1"
            and len(data["points"]) == data["generation"] == generation,
            "policy",
        )
        point = data["points"][-1]
        require(
            (point["attempt"], point["parent"], point["branch"], point["speed"])
            == (generation, generation - 1, 1, speed)
            and len(point["roots"]) == size,
            "trial",
        )
    left, right = (data["points"][-1]["roots"] for data in (reference, count))
    roots = left + right
    validate_fields(roots, roots[0]["origins"][0])
    for r in roots:
        require(
            len(r["vector"]) == 908
            and r["stamp"] == roots[0]["stamp"]
            and r["keys"] == roots[0]["keys"]
            and 0 <= Q(r["residual_upper"]) <= Q("1e-12"),
            "right pair",
        )
    require(relation(left, 0, 1) == "exact", "reference conjugacy")
    subsets = {ids: relation(right, *ids) for ids in combinations(range(n), 2)}
    require(sum(v == "exact" for v in subsets.values()) == n // 2, "expected conjugate pairs")
    fields = list(map(amplitudes, roots))
    summary, pairs = pair_values(
        left,
        right,
        fields[:2],
        fields[2:],
        D("0.25"),
        speed=speed,
        refinement=True,
        duration=True,
        allow_antipodal=True,
    )
    gram = [[prod(x, y)[:2] for y in fields] for x in fields]
    require(
        all(gram[i][j] == conj(gram[j][i]) for i in range(len(roots)) for j in range(len(roots))),
        "non-Hermitian mass",
    )

    def block(xs, ys):
        return [[gram[i][j] for j in ys] for i in xs]

    base = (0, 1)
    summary["axis"] = "space" if space else "manufactured" if manufactured else "count"
    summary["subsets"] = []
    for ids, label in subsets.items():
        js = [i + 2 for i in ids]
        decision, estimate = angle(block(base, base), block(js, js), block(base, js))
        summary["subsets"].append(
            {"fine": list(ids), "conjugacy": label, "angle": decision, "angle_rad": estimate}
        )
    return summary, pairs


def verify(expected, results):
    summary, pairs = expected
    space = summary["axis"] == "space"
    if space:
        results = [results]
    require(len(results) == len(summary["subsets"]), "subset count")
    seen = {}
    for spec, actual in zip(summary["subsets"], results, strict=True):
        require(
            actual["speed"] == summary["speed"]
            and (
                space
                or (
                    actual["reference_conjugacy"] == "exact"
                    and actual["observed_conjugacy"] == spec["conjugacy"]
                )
            )
            and len(actual["groups"]) == 1,
            "subset identity",
        )
        g = actual["groups"][0]
        require(
            g["coarse"] == [0, 1] and g["fine"] == spec["fine"] and g["angle"] == spec["angle"],
            "subset angle or indices",
        )
        selected = {k: v for k, v in pairs.items() if k[1] in spec["fine"]}
        for row in g["pairs"]:
            ij = tuple(row["indices"])
            require(
                all(type(i) is int for i in ij) and type(row.get("turns", 0)) is int,
                "integer index",
            )
            require(seen.setdefault(ij, row) == row, "repeated comparison changed")
        verify_rows(selected, g["pairs"])
    return summary


def arguments():
    sys.set_int_max_str_digits(11000)
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("reference", "count", "subsets"):
        parser.add_argument(arg, type=read_json)
    kind = parser.add_mutually_exclusive_group()
    kind.add_argument("--space", action="store_true")
    kind.add_argument("--manufactured", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    args = arguments()
    print(
        json.dumps(
            verify(
                inspect(
                    args.reference, args.count, space=args.space, manufactured=args.manufactured
                ),
                args.subsets,
            ),
            indent=2,
        )
    )
