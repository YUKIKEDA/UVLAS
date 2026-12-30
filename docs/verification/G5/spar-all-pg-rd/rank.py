"""Check the exact supported sequence against the published modular ranks."""

import csv
import json
from pathlib import Path


def verify():
    def load(path):
        with Path(path).open(newline="") as file:
            return [tuple(map(int, row)) for row in csv.reader(file)]

    exact = load("supported.csv")
    lower = load("../spar-overlap-rd/supported-mod.csv")
    prefix = load("../spar-overlap-rd/supported-prefix.csv")
    if [j for j, _ in exact] != list(range(64)):
        raise ValueError("incomplete rank")
    if exact[: len(prefix)] != prefix:
        raise ValueError("prefix mismatch")
    with Path("../skin-ranks-recovered-linux.csv").open(newline="") as file:
        local = [int(row["local_rank"]) for row in csv.DictReader(file) if row["patch"] == "main"]
    if local != [295, 325, 325, 325] * 16:
        raise ValueError("local rank")
    pg = 3 * (sum(local) - exact[-1][1])
    z = 3 * (128 * 98 - 16)
    return {
        "local": sum(local),
        "scalar_constraints": exact[-1][1],
        "pg": pg,
        "auxiliary": z,
        "beam": 96,
        "total": pg + z + 96,
        "matching": exact == lower,
    }


if __name__ == "__main__":
    result = verify()
    print(json.dumps(result, indent=2))
    raise SystemExit(not result["matching"])
