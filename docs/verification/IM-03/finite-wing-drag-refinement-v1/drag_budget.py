"""Audit frozen finite-wing induced drag budgets and a separate analytic limit."""

import json
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[4]
RECORDS = ROOT / "rd/aero/finite-wing/records"
FILES = {
    "current": (
        RECORDS / "drag-common-limit-result.json",
        "c875d9a995b4129b61e50a7d0fb1184108a3387f17fda4fd28eeebaaddfc9aa5",
    ),
    "old": (
        RECORDS / "finite-wing-drag-diagnostic-result.json",
        "278343126105650fc6a2cb0f56b1625b4d4d9196c96abcfbc78032d3d44e895e",
    ),
    "elliptic": (
        RECORDS / "trefftz-midpoint-operator-result.json",
        "331a99b7020ee04ab46bd4fdb20dff5c2cdf5122e46ba96f39358653fb034e35",
    ),
    "index": (
        ROOT / "rd/build-artifacts.index.json",
        "35f3ca8b3323129d611e8098ed3859a7839ad05c99a92c776ab63db90b76d439",
    ),
}
TERMS = ("width_extrapolation", "chord_remainder", "mixed_chord_span", "core_fine", "core_chord")


def read(key):
    path, expected = FILES[key]
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError("Changed drag evidence")
    return json.loads(raw, parse_float=arb)


def trust(sources, index):
    checks = [0, 0]
    for path, digest in sources.items():
        outside = path.startswith("build/")
        value = index[path]["sha256"] if outside else sha256((ROOT / path).read_bytes()).hexdigest()
        if value != digest:
            raise ValueError("Changed drag input or index entry")
        checks[int(outside)] += 1
    if checks != [10, 27]:
        raise ValueError("Wrong input count")
    return {"files": checks[0], "indices_only": checks[1]}


def elliptic(n):
    # Integrate the jump contribution by parts on the discrete strips.
    y = [-(arb(j) / n).cos_pi() for j in range(n + 1)]
    widths = [b - a for a, b in pairwise(y)]
    mid = [(a + b) / 2 for a, b in pairwise(y)]
    strength = [(1 - p * p).sqrt() * h for p, h in zip(mid, widths, strict=True)]
    strips = list(zip(y[:-1], y[1:], strength, strict=True))
    total = arb(0)
    for p, s in zip(mid, strength, strict=True):
        total -= s * sum(g / ((p - a) * (p - b)) for a, b, g in strips)
    return total * 3 / (10 * arb.pi())


def close(candidate, expected):
    if not abs(candidate - expected) < arb("1e-11") * max(arb(1), abs(expected).upper()):
        raise ValueError(("Disagreement with archived observation", str(candidate), str(expected)))


def verify_ellipse(records):
    result = []
    limit = arb.pi() * 3 / 20
    last = arb(1)
    for n, row in zip((32, 64, 128, 256, 512, 1024, 2048), records, strict=True):
        if row["n"] != n or row["case"] != "prescribed_elliptic_circulation":
            raise ValueError("Wrong elliptic grid")
        drag = elliptic(n)
        error = abs(drag / limit - 1)
        close(limit, row["exact"])
        close(drag, row["drag"])
        close(error, row["relative_error"])
        if not error < last:
            raise ValueError("Nondecreasing elliptic error")
        last = error
        result.append({"strips": n, "drag": str(drag), "relative_error": str(error)})
    if not last < arb("0.001"):
        raise ValueError("Elliptic control misses 0.1%")
    return result


def legacy(data):
    if data["passed"] is not False or data["finite_grid_near_far_identity_passed"] is not False:
        raise ValueError("Changed old comparison")
    failed = []
    for item in data["records"]:
        row = item.get("result", {})
        if "far_near_difference" not in row:
            continue
        diff = row["regularized_far_drag"] / row["near_drag"] - 1
        close(diff, row["far_near_difference"])
        if not abs(diff) > arb("0.01"):
            raise ValueError("Old miss no longer detected")
        failed.append({"case": item["case"], "signed_relative_difference": str(diff)})
    if len(failed) != 6:
        raise ValueError("Incomplete historical regressions")
    return failed


def width(values):
    if len(values) != 4:
        raise ValueError("Expected four span resolutions")
    increments = [b - a for a, b in pairwise(values)]
    if not all(v > 0 for v in increments):
        raise ValueError("Nonmonotone width series")
    orders = []
    limits = []
    for i in range(2):
        a, b = increments[i : i + 2]
        if not a > b:
            raise ValueError("No resolved width limit")
        orders.append((a / b).log() / arb(2).log())
        limits.append(values[i + 2] + b * b / (a - b))
    if not all(p > arb("0.5") for p in orders) or not abs(orders[0] - orders[1]) < arb("0.25"):
        raise ValueError("Inconsistent width orders")
    return orders, limits


def conservative(near, target, unc):
    lower = abs(target) - unc
    if not unc >= 0 or not lower > 0:
        raise ValueError("Unresolved reference range")
    return ((abs(near - target) + unc) / lower).upper()


def assess(row):
    orders, limits = width(row["reference_finite_width_series"])
    for current, old in zip(
        orders + limits, row["width_orders"] + row["neighbor_width_limits"], strict=True
    ):
        close(current, old)
    terms = row["reference_absolute_uncertainty_components"]
    if set(terms) != set(TERMS) or not all(v > 0 for v in terms.values()):
        raise ValueError("Missing or invalid uncertainty")
    extrapolation = 3 * abs(limits[1] - limits[0]) / 2
    close(extrapolation, terms["width_extrapolation"])
    uncertainty = max(extrapolation.upper(), terms["width_extrapolation"].upper()) + sum(
        terms[k] for k in TERMS[1:]
    )
    reference = limits[-1] + row["chord_correction"]
    near = row["candidate_raw_near"] + row["material_self_roundoff_correction"]
    far = row["candidate_trefftz"]
    if not near > 0 or not far > 0 or not reference > 0:
        raise ValueError("Unexpected drag sign")
    pair = abs(near - far) / far
    combined = (abs(near - reference) + uncertainty) / reference
    close(near, row["candidate_near"])
    close(reference, row["reference_limit"])
    close(pair, row["same_width_near_far"])
    close(abs(near - reference) / reference, row["candidate_to_reference_limit"])
    close(uncertainty / reference, row["reference_relative_uncertainty"])
    close(combined, row["combined_relative_indicator"])
    width_bound = conservative(near, reference, uncertainty)
    # Room for a further absolute change to the *near* candidate only.
    pair_room = (far / 100 - abs(near - far)).lower()
    reference_room = ((reference - uncertainty) / 100 - abs(near - reference) - uncertainty).lower()
    if not pair_room > 0 or not reference_room > 0:
        raise ValueError("No common reserve")
    return {
        "dihedral_deg": row["dihedral"],
        "span_orders": [str(x) for x in orders],
        "extrapolated_estimate": str(reference),
        "uncertainty_indicator": str(uncertainty),
        "corrected_near": str(near),
        "midpoint_far": str(far),
        "near_far_percent_upper": str((100 * pair).upper()),
        "near_reference_percent_upper": str((100 * width_bound).upper()),
        "additional_near_change_lower": str(min(pair_room, reference_room)),
    }


def verify():
    current = read("current")
    if (
        current["reference_uncertainty_is_rigorous_bound"] is not False
        or current["old_log_energy_comparison_remains_failed"] is not True
        or [r["dihedral"] for r in current["records"]] != [0, 5]
    ):
        raise ValueError("Changed scope or wings")
    return {
        "files": trust(current["sources"], read("index")["files"]),
        "units": "N/rad^2",
        "reference_uncertainty_is_rigorous_bound": False,
        "old_failed": legacy(read("old")),
        "budgets": [assess(r) for r in current["records"]],
        "elliptic_control": verify_ellipse(read("elliptic")["records"][:7]),
    }


if __name__ == "__main__":
    ctx.prec = 192
    print(json.dumps(verify(), indent=2, sort_keys=True))
