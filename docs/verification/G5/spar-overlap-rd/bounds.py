"""Bound the assembled nullity with exact prefix kernels and modular rank."""

import csv
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent


def cumulative(name):
    rows = []
    with (BASE / name).open() as stream:
        for index, rank in csv.reader(stream):
            if int(index) != len(rows) or int(rank) < (rows[-1] if rows else 0):
                raise ValueError(name)
            rows.append(int(rank))
    if not 1 <= len(rows) <= 64:
        raise ValueError(name)
    return rows


def bounds(fixed):
    name = "supported" if fixed else "free"
    modular = cumulative(f"{name}-mod.csv")
    exact = cumulative(f"{name}-prefix.csv")
    descending = cumulative(f"{name}-descending.csv")
    if (
        len(modular) != 64
        or exact != modular[: len(exact)]
        or descending != modular[: len(descending)]
    ):
        raise ValueError(name)
    with (BASE.parent / "skin-ranks-recovered-linux.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["patch"] == "main"]
    if [(int(r["i"]), int(r["j"])) for r in rows] != [divmod(i, 4) for i in range(64)]:
        raise ValueError("main wing layout")
    volume = [int(r["local_rank"]) for r in rows]
    count = max(len(exact), len(descending))
    lower = 3 * (sum(volume[:count]) - modular[count - 1])
    upper = 3 * (sum(volume) - modular[-1])
    if not 0 <= lower <= upper:
        raise ValueError("bounds")
    beam = 6 * (17 - fixed)
    extra = 3 * ((65 - fixed) * 38 - (17 - fixed))
    return {
        "root_fixed": fixed,
        "exact_panels": [len(exact), len(descending)],
        "prefix_volume": sum(volume[:count]),
        "prefix_rank": modular[count - 1],
        "pg_bounds": [lower, upper],
        "extra": extra,
        "beam": beam,
        "total_bounds": [x + beam + extra for x in (lower, upper)],
    }


if __name__ == "__main__":
    print(json.dumps([bounds(False), bounds(True)], indent=2))
