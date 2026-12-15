"""Compare two successive chord and span increments on the full refinement rectangle."""

import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

import complete_grid as source

CHORD = (8, 16, 32)
SPAN = (96, 192, 384)
OUTPUTS = ("Fz", "My", *(f"band_{i + 1}" for i in range(20)))


def table(folder, d):
    old = json.loads((source.bands.PRIOR / "horseshoes.json").read_bytes(), parse_float=Q)
    result = {}
    for m, n in product(CHORD, SPAN):
        if (m, n) in source.MISSING:
            r = json.loads((folder / f"d{d}-m{m}-n{n}.json").read_bytes(), parse_float=Q)
            if (r["dihedral"], r["chord"], r["span"]) != (d, m, n):
                raise ValueError("Exchanged grid metadata")
        else:
            r = old[f"d{d}-m{m}-n{n}"]["ideal"]
        if not (
            0 <= r["residual"] < Q("1e-11")
            and min(r["bands"]) > 0
            and abs(sum(r["bands"]) - r["Fz"]) <= Q("1e-11") * abs(r["Fz"])
        ):
            raise ValueError("Failed original residual or strip conservation")
        result[m, n] = dict(zip(OUTPUTS, [r["Fz"], r["My"], *r["bands"]], strict=True))
    return result


def increments(x, y, z):
    first, second = y - x, z - y
    if not first:
        raise ValueError("Zero initial increment")
    return {"first": str(first), "second": str(second), "ratio": str(second / first)}


def compare(a):
    chord = [increments(*(a[m, n] for m in CHORD)) for n in SPAN]
    span = [increments(*(a[m, n] for n in SPAN)) for m in CHORD]
    interaction = [
        a[u, v] - a[m, v] - a[u, n] + a[m, n]
        for (m, u), (n, v) in product(pairwise(CHORD), pairwise(SPAN))
    ]
    # Previous indicator used only the first two span counts for the chord contribution.
    initial = max(abs(Q(row["second"])) for row in chord[:2])
    refined = abs(Q(chord[-1]["second"]))
    denominator = abs(a[16, 384])
    if not denominator:
        raise ValueError("Zero budget denominator")
    return {
        "chord": chord,
        "span": span,
        "mixed": [str(v) for v in interaction],
        "prior_chord": str(initial),
        "new_chord": str(refined),
        "excess": str(max(0, refined - initial) / denominator),
        "mixed_relative": str(abs(interaction[-1]) / denominator),
    }


def revised(d, reference, changes):
    data = (source.bands.PRIOR / "comparison.json").read_bytes()
    if (
        sha256(data).hexdigest()
        != "7ccd1c8f251894197c587f89d921732550ce00163c95cd90d61f50b2dbb99ab6"
    ):
        raise ValueError("Different four-term comparison")
    rows = json.loads(data, parse_float=Q)["comparisons"]
    prior = next(v for v in rows if v["dihedral"] == d)
    totals = next(r["relative"] for r in prior["changes"] if r["source"] == "sum")
    updated = {k: totals[k] + Q(changes[k]["excess"]) for k in OUTPUTS}
    labels = OUTPUTS[2:]
    squared = sum((reference[k] * updated[k]) ** 2 for k in labels) / sum(
        reference[k] ** 2 for k in labels
    )
    return {"components": {k: str(v) for k, v in updated.items()}, "band_l2_squared": str(squared)}


def evaluate(folder):
    reports = []
    for d in (0, 5):
        rows = table(folder, d)
        changes = {key: compare({grid: row[key] for grid, row in rows.items()}) for key in OUTPUTS}
        reports.append(
            {"dihedral": d, "changes": changes, "updated": revised(d, rows[16, 384], changes)}
        )
    return reports


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    print(json.dumps(evaluate(p.parse_args().folder), indent=2, sort_keys=True))
