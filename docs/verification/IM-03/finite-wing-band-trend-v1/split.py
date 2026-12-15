"""Separate changes in cell averages from redistribution across the fixed band cuts."""

import argparse
import json
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path


def width(a, b, lo, hi):
    return max(Q(0), min(hi, b) - max(lo, a))


def partition(old, new, cuts):
    y = old["boundaries"]
    x = new["boundaries"]
    if x[::2] != y or len(x) != 2 * len(y) - 1 or not all(a < b for a, b in pairwise(x)):
        raise ValueError("Non-nested span lattice")
    lo, hi = cuts
    if not y[0] <= lo < hi <= y[-1]:
        raise ValueError("Invalid band")
    mean = split = Q(0)
    for j, (a, b) in enumerate(pairwise(y)):
        if b <= lo or hi <= a:
            continue
        c = x[2 * j + 1]
        h, k = c - a, b - c
        u, v = width(a, c, lo, hi), width(c, b, lo, hi)
        f, g = new["density"][2 * j : 2 * j + 2]
        avg = (h * f + k * g) / (h + k)
        mean += (u + v) * (avg - old["density"][j])
        split += (u * k - v * h) * (f - g) / (h + k)
    return mean, split


def read(folder, d, n):
    r = json.loads((folder / f"d{d}-n{n}.json").read_bytes(), parse_float=Q)
    y = r["boundaries"]
    if not (
        r["span"] == n
        and r["dihedral"] == d
        and len(y) == n + 1
        and len(r["density"]) == n
        and n % 2 == 0
        and y[0] == -4
        and y[-1] == 4
        and y[n // 2] == 0
        and len(r["bands"]) == 20
        and 0 <= r["residual"] < Q("1e-11")
    ):
        raise ValueError("Changed grid record")
    return r


def evaluate(folder, d):
    data = [read(folder, d, n) for n in (96, 192, 384, 768)]
    out = []
    for j in range(20):
        cuts = (Q(2 * j - 20, 5), Q(2 * j - 18, 5))
        changes = []
        for old, new in pairwise(data):
            avg, split = partition(old, new, cuts)
            if abs(avg + split - new["bands"][j] + old["bands"][j]) > Q("1e-8"):
                raise ValueError("Inconsistent integrated band load")
            changes.append(
                {"cell_average": str(avg), "redistribution": str(split), "total": str(avg + split)}
            )
        out.append({"band": j + 1, "changes": changes})
    return {"dihedral": d, "records": out}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    root = p.parse_args().folder
    print(json.dumps([evaluate(root, d) for d in (0, 5)], indent=2, sort_keys=True))
