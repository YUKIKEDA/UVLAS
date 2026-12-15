"""Bound each leg of the harmonic comparison without cancelling different errors."""

import json
import sys
from pathlib import Path

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
FINE = HERE.parent / "dihedral-m128n256-recovery-v1"
sys.path.insert(0, str(FINE))
import compare_direct as direct  # noqa: E402

COARSE = direct.PRODUCT.parent
HASHES = {
    "positive": "45d726be0f6caaee31f4802fcaaed0aeb1ddec593b11a1030272d9b219675292",
    "ideal": "c16d390181cd7b3148c54cf847216eaccc5378a00db221ab8144bfdc762d70f9",
    "fine": "d8cd2cf8bd5c836111da74f24c30e637015a4a3db78822d150b473bbe2691996",
    "product": direct.PRODUCT_SHA,
}
TERMS = ("product", "core", "grid", "wake")
KEYS = [(label, drive) for label in direct.LABELS for drive in direct.DRIVES]


def disk(row, field, width):
    value = row[field]
    return acb(arb(value["real"]), arb(value["imag"])), arb(row[width])


def coarse_rows(body, core_m):
    rows = body["observations"]
    if (
        body["case"] != [5, 64, 128]
        or body["core_m"] != core_m
        or body["original_rows"] != 16384
        or [(r["wing_quantity"], r["drive"]) for r in rows] != KEYS
    ):
        raise ValueError("Exchanged coarse grid, core or observation")
    return [disk(row, "center", "absolute_radius") for row in rows]


def load_coarse(name, core_m):
    path = COARSE / f"{name}-observations.json"
    if direct.digest(path) != HASHES[name]:
        raise ValueError("Wrong coarse receipt")
    return coarse_rows(direct.read(path), core_m)


def gap(left, right):
    a, r = left
    b, s = right
    length = abs(a - b)
    return max(arb(0), (length.lower() - r.upper() - s.upper()).lower()), (
        length.upper() + r.upper() + s.upper()
    ).upper()


def bounds(disks, cutoff):
    product, positive, ideal, fine, infinite = disks
    for center, width in (product, positive, ideal, fine, infinite, cutoff):
        if not center.is_finite() or not width.is_finite() or not width >= 0:
            raise ValueError("Invalid disk")
    low = (abs(infinite[0]) - infinite[1]).lower()
    if not low > 0:
        raise ValueError("Unresolved final reference")
    if not (fine[0] + cutoff[0]).overlaps(infinite[0]):
        raise ValueError("Inconsistent signed wake correction")
    # The signed correction bounds the change itself. Do not charge
    # the shared finite-grid uncertainty a second time for this leg.
    ranges = (
        gap(product, positive),
        gap(positive, ideal),
        gap(ideal, fine),
        gap(cutoff, (acb(0), arb(0))),
    )
    total = sum(upper for _, upper in ranges).upper()
    relative = (total / low).upper()
    # A disk not containing zero subtends at most this half-angle.
    if not relative < 1:
        raise ValueError("No phase bound for a disk reaching zero")
    phase = (relative.asin() * 180 / arb.pi()).upper()
    tolerance = min(arb("0.01").lower(), (arb.pi() / 300).sin().lower())
    slack = ((low * tolerance - total) / (1 + tolerance)).lower()
    rest = (ranges[0][1] + ranges[1][1] + ranges[3][1]).upper()
    return {
        "terms": {
            name: {"lower": str(a), "upper": str(b), "percent_upper": str((100 * b / low).upper())}
            for name, (a, b) in zip(TERMS, ranges, strict=True)
        },
        "grid_exceeds_other_terms": ranges[2][0] > rest,
        "reference_magnitude_lower": str(low),
        "distance_upper": str(total),
        "relative_amplitude_percent_upper": str((100 * relative).upper()),
        "phase_degrees_upper": str(phase),
        "within_fixed_grid_comparison_budget": relative <= arb("0.01") and phase <= arb("0.6"),
        "additional_radius_lower": str(slack) if slack >= 0 else None,
    }


def evaluate():
    positive = load_coarse("positive", 1e-5)
    ideal = load_coarse("ideal", 0.0)
    if direct.digest(FINE / "formal/actions/observations.json") != HASHES["fine"]:
        raise ValueError("Wrong fine grid receipt")
    rows = direct.qualified(FINE / "formal")
    product = direct.product()
    outputs = []
    for key, p, z, item in zip(KEYS, positive, ideal, rows, strict=True):
        label, drive = key
        result = bounds(
            (
                product[key],
                p,
                z,
                disk(item, "finite_center", "finite_radius"),
                disk(item, "center", "radius"),
            ),
            disk(item, "signed_cutoff_center", "cutoff_remaining_radius"),
        )
        outputs.append(
            dict(
                wing_quantity=label,
                drive=drive,
                unit="N" if label.endswith("Fz") else "N*m",
                **result,
            )
        )
    return {"inputs": HASHES, "spatial_limit_certified": False, "observations": outputs}


if __name__ == "__main__":
    ctx.prec = 192
    print(json.dumps(evaluate(), sort_keys=True, indent=2, allow_nan=False))
