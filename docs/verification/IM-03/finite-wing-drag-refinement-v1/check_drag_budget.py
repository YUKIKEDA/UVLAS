"""Independent decimal and synthetic checks for the frozen drag budgets."""

import copy
import json
from decimal import Decimal, localcontext
from pathlib import Path

import drag_budget as budget
from flint import arb, ctx


def compare(raw, reference):
    scalar = Decimal(raw.strip("[]").split()[0])
    if abs(scalar - reference) > Decimal("1e-43"):
        raise ValueError(("Independent drag check differs", scalar, reference))


def decimal_check(raw, out):
    values = raw["reference_finite_width_series"]
    limits = []
    for j in range(2):
        a, b, c = values[j : j + 3]
        # Aitken's delta-squared form, not the order-based extrapolation.
        limits.append((a * c - b * b) / (a + c - 2 * b))
    terms = raw["reference_absolute_uncertainty_components"]
    radius = max(Decimal("1.5") * abs(limits[0] - limits[1]), terms["width_extrapolation"])
    for key in ("chord_remainder", "core_chord", "core_fine", "mixed_chord_span"):
        radius += terms[key]
    ideal = limits[1] + raw["chord_correction"]
    near = raw["candidate_raw_near"] + raw["material_self_roundoff_correction"]
    far = raw["candidate_trefftz"]
    lo = ideal - radius
    hi = ideal + radius
    if not near > hi > lo > 0 or not near > far > 0:
        raise ValueError("Unexpected ordering of drag estimates")
    # For these positive cases the larger relative error occurs at the low endpoint.
    reference = max(abs(near / end - 1) for end in (lo, hi))
    room = min(Decimal("1.01") * min(lo, far) - near, near - Decimal("0.99") * max(hi, far))
    for key, target in (
        ("additional_near_change_lower", room),
        ("uncertainty_indicator", radius),
        ("near_far_percent_upper", 100 * (near / far - 1)),
        ("near_reference_percent_upper", 100 * reference),
    ):
        compare(out[key], target)
    for wrong in (abs(near - hi) / lo, (near - lo) / ideal, (near - lo) / hi):
        reject(compare, out["near_reference_percent_upper"], wrong * 100)
        if abs(reference - wrong) < Decimal("1e-6"):
            raise ValueError("Insensitive uncertainty mutation")


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("Unrejected invalid drag record")


def main():
    report = json.loads(Path(__file__).with_name("drag-budget.json").read_bytes())
    current = budget.read("current")
    with localcontext() as c:
        c.prec = 80
        raw = json.loads(budget.FILES["current"][0].read_bytes(), parse_float=Decimal)
        for i, row in enumerate(raw["records"]):
            decimal_check(row, report["budgets"][i])
    if not budget.elliptic(2).contains(6 / (5 * arb.pi())):
        raise ValueError("Two-strip analytic limit differs")
    first = current["records"][0]
    no_mixed = {
        **first,
        "reference_absolute_uncertainty_components": first[
            "reference_absolute_uncertainty_components"
        ].copy(),
    }
    del no_mixed["reference_absolute_uncertainty_components"]["mixed_chord_span"]
    reject(budget.assess, no_mixed)
    reject(budget.conservative, arb(1), arb(1), arb(1))
    reject(budget.conservative, arb(1), arb(1), arb(-1))
    reject(budget.width, list(map(arb, (0, 1, 3, 5))))
    reject(budget.width, list(map(arb, (0, 8, 9, 8))))
    reject(budget.width, list(map(arb, (0, 8, 12, 13))))
    reject(budget.width, list(map(arb, (0, 8, 14, 19))))
    incorrect = copy.deepcopy(current["sources"])
    incorrect[next(k for k in incorrect if k.startswith("build/"))] = "0" * 64
    reject(budget.trust, incorrect, budget.read("index")["files"])
    old = budget.read("old")
    old["records"][1]["result"]["regularized_far_drag"] = old["records"][1]["result"]["near_drag"]
    reject(budget.legacy, old)
    print("8 decimal checks, two-strip analytic control, 9 rejections, 6 uncertainty mutations")


if __name__ == "__main__":
    ctx.prec = 192
    main()
