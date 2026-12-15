"""Audit serialized contraction bounds by exact rational arithmetic on Cartesian boxes."""

import json
from decimal import Decimal
from fractions import Fraction as Q
from itertools import pairwise

import contraction
from flint import acb, arb, ctx


def endpoints(token):
    center, sep, radius = token.strip("[]").partition(" +/- ")
    x = Q(center)
    r = Q(radius) if sep else 0
    return x - r, x + r


def check_distance(a, b, reported):
    low, high = map(Q, reported)
    r = sum(endpoints(row["radius"])[1] for row in (a, b))
    near = far = Q(0)
    for k in ("real", "imag"):
        left, right = endpoints(a["center"][k])
        start, end = endpoints(b["center"][k])
        near += max(0, left - end, start - right) ** 2
        far += max(abs(left - end), abs(right - start)) ** 2
    if not (0 < low <= high and high >= r and (low + r) ** 2 <= near and (high - r) ** 2 >= far):
        raise ValueError("Incorrect distance enclosure")
    return low, high


def check_ratios(row, gaps):
    ratios = []
    for pair, ((a, b), (c, d)) in zip(row["ratio_bounds"], pairwise(gaps), strict=True):
        lower, upper = map(Q, pair)
        if not (0 < lower <= upper and lower * b <= c and upper * a >= d):
            raise ValueError("Incorrect successive ratio")
        ratios.append((lower, upper))
    return max(t[0] for t in ratios), max(t[1] for t in ratios)


def audit(report):
    data = contraction.read()
    counts = {"incompatible": 0, "compatible": 0, "unresolved": 0}
    for row, *inputs, budget in zip(report["observations"], *data, strict=True):
        if any(row[name] != budget[name] for name in ("wing_quantity", "drive", "unit")):
            raise ValueError("Mismatched output")
        gaps = [
            check_distance(x, y, pair)
            for (x, y), pair in zip(pairwise(inputs), row["increment_bounds"], strict=True)
        ]
        low, high = check_ratios(row, gaps)
        a, b = gaps[-1]
        s = Q(row["additional_radius"])
        if not 0 < s <= endpoints(budget["additional_radius_lower"])[0]:
            raise ValueError("Increased slack")
        left, right = Q(row["q_sufficient"]), Q(row["q_optimistic"])
        if not 0 < left <= right < 1 or left * b > s * (1 - left) or right * a < s * (1 - right):
            raise ValueError("Incorrect uniform ratio ceiling")
        outcome = "unresolved"
        if low * a > s * (1 - low):
            outcome = "incompatible"
        if high * b <= s * (1 - high):
            outcome = "compatible"
        if outcome != row["conditional_test"] or row["strict_decrease"] != (high < 1):
            raise ValueError("Unjustified test result")
        counts[outcome] += 1
    if counts != {"incompatible": 6, "compatible": 10, "unresolved": 0}:
        raise ValueError("Changed count")
    return counts


def reject(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise ValueError("Fault accepted")


def controls():
    # A halving sequence 4, 2, 1 leaves exactly one unit of future changes.
    for scale in ("0.125", "1", "512"):
        exact = [[str(Decimal(scale) * i)] * 2 for i in (4, 2, 1)]
        if contraction.compare(exact, scale)["conditional_test"] != "compatible":
            raise ValueError("Exact boundary rejected")
        if (
            contraction.compare(exact, str(Decimal(scale) / 2))["conditional_test"]
            != "incompatible"
        ):
            raise ValueError("Missing remaining increments")
        varied = [exact[0], exact[1], [str(Decimal(scale) / 2), str(Decimal(scale) * 2)]]
        if contraction.compare(varied, scale)["conditional_test"] != "unresolved":
            raise ValueError("Large uncertainty mistaken for a pass")
    reject(contraction.distance, (acb(2), arb(1)), (acb(3), arb(0)))
    reject(contraction.compare, [["1", "1"]] * 3, "0")
    for field in (
        "conditional_test",
        "additional_radius",
        "q_sufficient",
        "q_optimistic",
        "increment_bounds",
        "ratio_bounds",
    ):
        report = json.loads((contraction.HERE / "contraction.json").read_bytes())
        first = report["observations"][0]
        if field.endswith("bounds"):
            first[field][0][0] = "9e19"
        else:
            first[field] = "incompatible" if field == "conditional_test" else "2"
        reject(audit, report)


if __name__ == "__main__":
    ctx.prec = 192
    controls()
    print(audit(json.loads((contraction.HERE / "contraction.json").read_bytes())))
