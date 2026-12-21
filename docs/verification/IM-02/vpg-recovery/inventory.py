"""Rebuild the S21 evidence inventory. Review labels are manual, not test results."""

import csv
import json
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

SERIES = {
    "mass-paired-quality-result.json": ("R4", 24),
    "mass-paired-coefficient-input-result.json": ("R4", 4),
    "paired-shell-r5-domain-v2-result.json": ("R5", 4),
}


def inventory(root: Path) -> list[list[object]]:
    sources = root / "rd/structure/main-shell/paired-geometry/records"
    product = root / "docs/verification/IM-01/pg-vpg-finite-conditioning/result.json"
    cases = json.loads(product.read_bytes())["cases"]
    reference = {}
    for name, (_, size) in SERIES.items():
        data = json.loads((sources / name).read_bytes(), parse_float=Fraction)
        if data["passed"] is not True or len(data["records"]) != size:
            raise ValueError(name)
        for index, row in enumerate(data["records"]):
            reference[name, index] = row
    result = []
    for case in cases:
        name, index = case["result"], case["record"]
        family, _ = SERIES[name]
        entry = reference.pop((name, index))
        if entry["n"] != case["n"] or entry["h"] != Fraction(case["thickness"]):
            raise ValueError(f"geometry mismatch {name} {index}")
        for quantity in ("error", "position", "stationarity"):
            if len(entry["observation"][quantity]) != 3:
                raise ValueError(f"expected three right-hand sides {name} {index}")
        if family == "R5" and not all(entry[k] for k in ("physical", "loads")):
            raise ValueError(f"missing physical reference {name} {index}")
        result.append(
            [
                family,
                name,
                index,
                case["shape"],
                case["n"],
                case["thickness"],
                case["rank"],
                case["points"],
                3,
                "geometry_integral" if family == "R5" else "open",
                "open",
                "open",
                "open",
                "open",
                "open",
                "open",
                "open",
                "open",
            ]
        )
    if reference or Counter(c["n"] for c in cases) != {1: 8, 2: 16, 4: 8}:
        raise ValueError("incomplete configuration set")
    return result


if __name__ == "__main__":
    base = (
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[4]
    )
    rows = inventory(base)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "series",
            "record_file",
            "index",
            "shape",
            "n",
            "h_m",
            "basis_rank",
            "gram_points",
            "reference_rhs",
            "physical_load",
            "energy_mass_trace",
            "equilibrium_displacement",
            "external_work",
            "layer_stress_axes",
            "modes_frequency",
            "cut_force_moment",
            "origin_shift",
            "recovery_budget",
        ]
    )
    writer.writerows(rows)
