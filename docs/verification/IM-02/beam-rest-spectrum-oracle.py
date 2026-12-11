# SPDX-License-Identifier: Apache-2.0
"""Exact discrete modes of the supported straight-beam verification Case."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q

L, density = Q(7, 4), Q(2)


def product(a, b):
    return [
        [sum(x * y for x, y in zip(u, v, strict=True)) for v in zip(*b, strict=True)] for u in a
    ]


def solve(a, rhs):
    n = len(a)
    rows = [list(x) + list(y) for x, y in zip(a, rhs, strict=True)]
    for j in range(n):
        pivot = next(i for i in range(j, n) if rows[i][j])
        rows[pivot], rows[j] = rows[j], rows[pivot]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [x - rows[i][j] * y for x, y in zip(rows[i], rows[j], strict=True)]
    return [r[n:] for r in rows]


def bending(shear, bend, rotary):
    # Independent stationary polynomial interpolation linearized at a straight rod.
    translation = (
        (Q(1), Q(-1), Q(0)),
        (Q(0), L / 2, -L / 2),
        (Q(0), Q(1), Q(0)),
        (Q(0), -L / 2, L / 2),
    )
    rotation = ((Q(0), Q(0)), (Q(1), Q(-1)), (Q(0), Q(0)), (Q(0), Q(1)))

    def gram(ai, aj):
        return sum(p * q / Q(i + j + 1) for i, p in enumerate(ai) for j, q in enumerate(aj))

    m = [
        [
            L
            * (
                density * gram(translation[i], translation[j])
                + rotary * gram(rotation[i], rotation[j])
            )
            for j in range(4)
        ]
        for i in range(4)
    ]
    b = [[-1 / L, Q(-1, 2), 1 / L, Q(-1, 2)], [Q(0), -1 / L, Q(0), 1 / L]]
    t = product(b, solve(m, list(zip(*b, strict=True))))
    reduced = [[L * shear * t[0][0], L * shear * t[0][1]], [L * bend * t[1][0], L * bend * t[1][1]]]
    trace = reduced[0][0] + reduced[1][1]
    det = reduced[0][0] * reduced[1][1] - reduced[0][1] * reduced[1][0]

    def dec(v):
        return Decimal(v.numerator) / Decimal(v.denominator)

    with localcontext() as ctx:
        ctx.prec = 75
        d = (dec(trace) ** 2 - 4 * dec(det)).sqrt()
        return [(dec(trace) - d) / 2, (dec(trace) + d) / 2], trace, det


with localcontext() as context:
    context.prec = 75
    results = [("axial", Decimal(1200) / 49)]
    for plane, values in [
        ("bending_y", bending(Q(40), Q(10), Q(2, 5))),
        ("bending_z", bending(Q(30), Q(15), Q(3, 10))),
    ]:
        modes, trace, det = values
        print(plane, "trace", trace, "determinant", det)
        results.extend((plane, mode) for mode in modes)
    results.append(("torsion", Decimal(19200) / 49))
    for name, value in sorted(results, key=lambda e: e[1]):
        print(name, value)
