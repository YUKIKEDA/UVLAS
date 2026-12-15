"""Check a joint refinement sequence against a fixed four-term harmonic budget."""

import json
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
SOURCES = {
    "dihedral-infinite-mixed-v1/high-m16n32.json": (
        "6436688d7827b3ae70df8d65e8be8417dd47cac41a87add049db57397f8a4536"
    ),
    "dihedral-infinite-mixed-v1/high-m32n64.json": (
        "28b9ebc75a46dce5e36d5cb9996af9c700a42274c9fbe0cfdd9d8518c480d1d3"
    ),
    "dihedral-axis-budget-v1/saved/actions/observations.json": (
        "a3f007ef27fbffd5fd4e2a298af9a7e3791ddb6e8c32ffda93ed290a9c7dda8c"
    ),
    "dihedral-m128n256-recovery-v1/formal/actions/observations.json": (
        "d8cd2cf8bd5c836111da74f24c30e637015a4a3db78822d150b473bbe2691996"
    ),
    "dihedral-separated-budget-v1/separated.json": (
        "d5e20ba20f5d4803033923f4c10024620d0faa8cfde20efaf7d8c60961f64286"
    ),
}
GRIDS = [[16, 32], [32, 64], [64, 128], [128, 256]]


def read():
    tables = []
    for filename, digest in SOURCES.items():
        raw = (HERE.parent / filename).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError("Changed harmonic response or budget")
        tables.append(json.loads(raw)["observations"])
    keys = [(r["wing_quantity"], r["drive"]) for r in tables[0]]
    if len(set(keys)) != 16 or any(
        [(r["wing_quantity"], r["drive"]) for r in data] != keys for data in tables
    ):
        raise ValueError("Misaligned observations")
    return tables


def decimal(x, upper):
    # Directed rounding of an exact dyadic endpoint to 32 significant digits.
    k, e = (x.upper() if upper else x.lower()).man_exp()
    with localcontext() as c:
        c.prec = 32
        c.rounding = ROUND_CEILING if upper else ROUND_FLOOR
        return str(Decimal(int(k) << max(0, int(e))) / Decimal(1 << max(0, -int(e))))


def disk(row):
    center = acb(*(arb(row["center"][key]) for key in ("real", "imag")))
    radius = arb(row["radius"])
    if not center.is_finite() or not radius.is_finite() or not radius >= 0:
        raise ValueError("Invalid harmonic enclosure")
    return center, radius


def distance(a, b):
    size = abs(a[0] - b[0])
    uncertainty = a[1].upper() + b[1].upper()
    low = decimal(size - uncertainty, False)
    high = decimal(size + uncertainty, True)
    if not arb(low) > 0:
        raise ValueError("Cannot bound the ratio with an unresolved increment")
    return [low, high]


def compare(gaps, slack):
    if not arb(slack) > 0:
        raise ValueError("No positive remaining budget")
    ratios = []
    for (a, b), (c, d) in pairwise(gaps):
        ratios.append([decimal(arb(c) / arb(b), False), decimal(arb(d) / arb(a), True)])
    lower = max(arb(item[0]) for item in ratios)
    upper = max(arb(item[1]) for item in ratios)
    s = arb(slack)
    lo, hi = map(arb, gaps[-1])
    sufficient = decimal(s / (s + hi), False)
    optimistic = decimal(s / (s + lo), True)
    if lower > arb(optimistic):
        outcome = "incompatible"
    elif upper <= arb(sufficient):
        outcome = "compatible"
    else:
        outcome = "unresolved"
    return {
        "increment_bounds": gaps,
        "ratio_bounds": ratios,
        "additional_radius": slack,
        "q_sufficient": sufficient,
        "q_optimistic": optimistic,
        "strict_decrease": upper < 1,
        "conditional_test": outcome,
    }


def evaluate():
    result = []
    for *records, budget in zip(*read(), strict=True):
        disks = list(map(disk, records))
        gaps = [distance(a, b) for a, b in pairwise(disks)]
        slack = decimal(arb(budget["additional_radius_lower"]), False)
        result.append(
            {key: budget[key] for key in ("wing_quantity", "drive", "unit")} | compare(gaps, slack)
        )
    return {
        "inputs": SOURCES,
        "grids": GRIDS,
        "observations": result,
        "spatial_limit_certified": False,
    }


if __name__ == "__main__":
    ctx.prec = 192
    print(json.dumps(evaluate(), indent=2, sort_keys=True))
