"""Check full residual rejection and exact strip projections by independent antiderivatives."""

import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import solve_bands
import split


def primitive(grid, b, project=False):
    b = Q(b)
    total = Q(0)
    axis = grid["boundaries"]
    rho = grid["density"]
    for j, density in enumerate(rho):
        a, c = axis[j : j + 2]
        if b >= c:
            total += (c - a) * density
        elif a < b:
            if project:
                i = j - j % 2
                x, y, z = axis[i : i + 3]
                part = (y - x) * rho[i] + (z - y) * rho[i + 1]
                # Strip off a fully counted left child if the cut lands in the right one.
                if j != i:
                    total -= (y - x) * rho[i]
                total += part * (b - x) / (z - x)
            else:
                total += (b - a) * density
            break
        elif b == a and project and j % 2:
            x, y, z = axis[j - 1 : j + 2]
            part = (y - x) * rho[j - 1] + (z - y) * density
            total += (part / (z - x) - rho[j - 1]) * (y - x)
            break
        else:
            break
    return total


def audit(folder, report):
    worst = Q(0)
    count = 0
    for d, group in zip((0, 5), report, strict=True):
        if group["dihedral"] != d:
            raise ValueError("Wrong wing")
        for band, row in enumerate(group["records"], 1):
            target = band in (4, 17)
            a, b, c = row["changes"]
            for key in ("cell_average", "redistribution", "total"):
                x, y, z = (abs(Q(r[key])) for r in (a, b, c))
                if not (z < y and (x < y if target and key == "total" else y < x)):
                    raise ValueError("Changed increment pattern")
            if target and not (
                Q(a["redistribution"]) > 0
                and Q(b["redistribution"]) > 0
                and Q(c["redistribution"]) < 0
            ):
                raise ValueError("Missing reversal at band cut")
        for k, n in enumerate((96, 192, 384)):
            old, new = [split.read(folder, d, m) for m in (n, n * 2)]
            previous = [Q(0)] * 3
            for band, row in enumerate(group["records"], 1):
                high = Q(2 * band, 5) - 4
                now = [primitive(old, high), primitive(new, high, True), primitive(new, high)]
                start, flat, end = [x - y for x, y in zip(now, previous, strict=True)]
                if row["band"] != band:
                    raise ValueError("Wrong strip")
                record = row["changes"][k]
                target = {
                    "cell_average": flat - start,
                    "redistribution": end - flat,
                    "total": end - start,
                }
                if {name: Q(value) for name, value in record.items()} != target:
                    raise ValueError("Inconsistent strip attribution")
                worst = max(
                    worst, abs(start - old["bands"][band - 1]), abs(end - new["bands"][band - 1])
                )
                previous = now
                count += 3
            if previous[1] != previous[2]:
                raise ValueError("Redistribution changed the total")
    if count != 360 or worst > Q("1e-8"):
        raise ValueError("Incomplete or altered observations")
    return count, float(worst)


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("Mutation escaped")


def controls():
    old = {"boundaries": [0, 4], "density": [Q(2)]}
    new = {"boundaries": [0, 1, 4], "density": [Q(5), Q(1)]}
    if split.partition(old, new, (0, 1)) != (0, 3) or primitive(new, 1, True) != 2:
        raise ValueError("Endpoint convention changed")
    if split.partition(old, new, (0, 4)) != (0, 0):
        raise ValueError("Non-conservative split")
    reject(split.partition, old, {"boundaries": [0, 1, 3]}, (0, 1))
    lattice = solve_bands.h.grid(4, 12, 5)
    x, rhs = solve_bands.solve(lattice, 12)
    solve_bands.verify(lattice, x, rhs, True)
    x[np.arange(len(x)) % 12 < 6] *= -1
    reject(solve_bands.verify, lattice, x, rhs, True)


if __name__ == "__main__":
    controls()
    here = Path(__file__).resolve().parent
    saved = json.loads((here / "changes.json").read_bytes())
    print("Exact comparisons, maximum strip difference", audit(here / "saved", saved))
    item = saved[0]["records"][3]["changes"][1]
    item["cell_average"], item["redistribution"] = item["redistribution"], item["cell_average"]
    reject(audit, here / "saved", saved)
