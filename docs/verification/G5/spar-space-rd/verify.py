"""Cross-check the trace experiment inputs against the Case and volume certificates."""

import csv
import json
import sys
from fractions import Fraction as Q
from pathlib import Path


def read(entry):
    return Q(int(entry["numerator"]), int(entry["denominator"]))


def validate(case, ranks, space):
    geometry = {p["id"]: p for p in case["model"]["geometry"]}
    volume = {
        (int(r["i"]), int(r["j"])): int(r["local_rank"]) for r in ranks if r["patch"] == "main"
    }
    total = 0
    nullity = 0
    if len(space) != 32:
        raise ValueError("incomplete")
    for ij, row in enumerate(space):
        i, j = divmod(ij, 2)
        panel = geometry[str(1001 + 4 * i + j)]
        if (int(row["row"]), int(row["column"])) != (i, j):
            raise ValueError("assignment")
        if volume[i, j] != int(row["volume_rank"]) or volume[i, j] != int(row["trace_rank"]) + int(
            row["kernel"]
        ):
            raise ValueError("rank")
        scale = Q(3, 40)
        chord = Q(2, 5) - scale * i / 6
        if panel["n"] != 2 or read(panel["width"]) != chord / (4 * scale) or read(panel["x0"]) != 0:
            raise ValueError("scale")
        if read(panel["skew"]) != Q(float.fromhex("0x1.74b49cf3902d4p-2")) - Q(j, 24):
            raise ValueError("skew")
        if panel["reference_length"] != 0.075 or panel["thickness"]["values"] != [0.001] * 4:
            raise ValueError("thickness")
        coeff = {tuple(item["powers"]): read(item["coefficient"]) for item in panel["coefficients"]}
        if any(a + b > 2 for a, b in coeff):
            raise ValueError("degree")
        for s in (0, Q(1, 2), 1):
            for t in (0, Q(1, 2), 1):
                c = chord - t * scale / 6
                start = chord * j / 4
                a = (j * c + s * chord) / 4
                value = scale * sum(x * s**m * t**n for (m, n), x in coeff.items())
                if value != scale * t / 25 + (a * (c - a) - start * (chord - start)) / 5:
                    raise ValueError("height")
        total += volume[i, j]
        nullity += int(row["kernel"])
    return total, nullity


if __name__ == "__main__":
    wing = json.loads(Path(sys.argv[1]).read_bytes())
    with Path(sys.argv[2]).open() as f, Path(sys.argv[3]).open() as g:
        raw = list(csv.DictReader(f))
        records = list(csv.DictReader(g))
    print(validate(wing, raw, records))
    for invalid in [records[:-1], [*records[:-1], dict(records[-1], trace_rank="0")]]:
        try:
            validate(wing, raw, invalid)
        except ValueError:
            continue
        raise RuntimeError("negative control")
