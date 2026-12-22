"""Check candidate 01 patch order and all deterministic local-rank observations."""

import argparse
import csv
from pathlib import Path

from check_columns import stations

FIELDS = "patch,i,j,raw_scalar,with_anchor_scalar,local_rank,digits,prime,actions,elapsed_ns"
INITIAL = Path(__file__).with_name("skin-ranks-linux.csv")
RECOVERED = Path(__file__).with_name("skin-ranks-recovered-linux.csv")
FAILURES = ("RankUnresolved", "ResourceExceeded")


def validate(directory: Path, result: Path) -> list[list[str]]:
    patches = [
        row
        for row in stations(directory).decode().splitlines()
        if row.startswith(("main ", "tail "))
    ]
    counts = {"main": [451, 451, 418, 451], "tail": [450, 451, 418, 451]}
    with result.open(newline="", encoding="ascii") as data:
        reader = csv.reader(data)
        if next(reader, []) != FIELDS.split(","):
            raise ValueError("invalid skin rank header")
        records = list(reader)
    if len(records) != 92:
        raise ValueError("missing or additional records")
    for patch, row in zip(patches, records, strict=True):
        name, i, _, j, _ = patch.split()
        expected = [name, i, j, "246", str(counts[name][int(j)])]
        if len(row) != 10 or row[:5] != expected or int(row[-1]) <= 0:
            raise ValueError(f"invalid record for {patch}")
        if row[5] in FAILURES:
            if row[6:9] != ["NA"] * 3:
                raise ValueError(f"partial result for {patch}")
        elif (
            not 0 < int(row[5]) <= int(row[4])
            or int(row[6]) not in (1, 2, 4, 8, 16, 32, 64, 128)
            or int(row[7]) not in (2147483647, 2147483629, 2147483587, 2147483579)
            or not 0 < int(row[8]) <= 100_000_000_000
        ):
            raise ValueError(f"invalid recovery diagnostics for {patch}")
    return records


def check(directory: Path, result: Path, initial: bool) -> None:
    baseline = validate(directory, INITIAL if initial else RECOVERED)
    records = validate(directory, result)
    for actual, expected in zip(records, baseline, strict=True):
        if actual[:-1] != expected[:-1]:
            raise ValueError(f"changed result {actual}, expected {expected}")
    for wing in ("main", "tail"):
        rows = [r for r in records if r[0] == wing]
        successes = [r for r in rows if r[5] not in FAILURES]
        if not initial and len(rows) != len(successes):
            raise ValueError(f"incomplete recovery for {wing}")
        print(wing, len(successes), "of", len(rows), "proved")
        print("scalar columns in proved patches", sum(int(r[5]) for r in successes))
        for failure in rows:
            if failure[5] in FAILURES:
                print(*failure[:3], failure[5])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("result", type=Path)
    parser.add_argument("--initial", action="store_true")
    args = parser.parse_args()
    check(args.directory, args.result, args.initial)
