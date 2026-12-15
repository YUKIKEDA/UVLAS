"""Integrate a bilinear velocity work using kinetic energy polarization."""

import json
from fractions import Fraction as Q
from pathlib import Path

# Entries are coefficients of (1,x,z) for each Cartesian velocity component.
fields = {
    "translation": ((1, 0, 0), (0, 0, 0), (0, 0, 0)),
    "depth": ((0, 0, 1), (0, 0, 0), (0, 0, 0)),
    "rotation": ((0, 0, 1), (0, 0, 0), (0, -1, 0)),
    "v": ((0, 0, 1), (0, 1, 0), (0, 0, 0)),
    "w": ((0, 1, 1), (0, 0, 0), (0, 0, 1)),
}


def kinetic(a, b, sign, rho):
    total = Q()
    for left, right in zip(a, b, strict=True):
        row = [x + sign * y for x, y in zip(left, right, strict=True)]
        for i, u in enumerate(row):
            for j, v in enumerate(row):
                p = 1 + (i == 1) + (j == 1)
                q = 1 + (i == 2) + (j == 2)
                for density, lo, hi in zip(
                    rho, (-Q(1, 2), Q(1, 8)), (Q(1, 8), Q(1, 2)), strict=True
                ):
                    total += density * u * v * (hi**q - lo**q) / (2 * p * q)
    return total


def work(rho, omit=False):
    pairs = [
        ("translation", "translation"),
        ("translation", "depth"),
        ("depth", "translation"),
        ("depth", "depth"),
        ("rotation", "rotation"),
        ("rotation", "translation"),
        ("v", "w"),
        ("w", "v"),
    ]
    values = {}
    for i, j in pairs:
        a, b = fields[i], fields[j]
        if omit:
            a = tuple((c, x, 0) for c, x, z in a)
            b = tuple((c, x, 0) for c, x, z in b)
        values[i + "_" + j] = (kinetic(a, b, 1, rho) - kinetic(a, b, -1, rho)) / 2
    return values


out = []
for rho, m, n, o in [
    ((1, 2), Q(11, 8), Q(15, 128), Q(191, 1536)),
    ((2, 1), Q(13, 8), -Q(15, 128), Q(193, 1536)),
]:
    values = work(rho)
    assert list(values.values()) == [m, n, n, o, o + m / 3, n, o + n / 2, o + n / 2]
    swapped = work(rho[::-1])
    omitted = work(rho, True)
    assert all(v != swapped[k] for k, v in values.items())
    assert sum(v != omitted[k] for k, v in values.items()) == 7
    out.append(
        {"density": rho, "exact": values, "swapped": swapped, "omitted": omitted}
    )
    print(rho, list(map(str, values.values())))
Path("mass.json").write_text(json.dumps(out, default=str, indent=2) + "\n")
