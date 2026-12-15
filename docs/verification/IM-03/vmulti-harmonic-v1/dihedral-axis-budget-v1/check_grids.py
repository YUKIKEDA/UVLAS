"""Exercise the wake correction and the historical disk checks separately."""

import copy
import json
import sys
from decimal import Decimal, localcontext
from pathlib import Path

import compare_grids as grids
from flint import arb, ctx


def case(finite, delta):
    def center(real):
        return {"real": str(real), "imag": "0"}

    return {
        "wing_quantity": "tail_My",
        "drive": "main-pitch",
        "finite_center": center(finite),
        "finite_radius": "0.125",
        "signed_cutoff_center": center(delta),
        "cutoff_remaining_radius": "0.0625",
        "center": center(finite + delta),
        "radius": "0.1875",
    }


def invalid(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise ValueError("Fault was not rejected")


def synthetic():
    first, second = case(12, 3), case(32, -2)
    budget = grids.compare(first, second)
    # Semi-infinite centers are 15 and 30. Two radii total 3/8, two extensions 1/8.
    if (
        arb(budget["complex_distance_lower"]) != arb("14.625")
        or arb(budget["complex_distance_upper"]) != arb("15.375")
        or arb(budget["change_in_grid_increment_upper"]) != arb("5.125")
    ):
        raise ValueError("Incorrect signed correction budget")
    invalid(grids.compare, first, case(14, 2))
    invalid(grids.compare, first, case(17, -2))
    for key, replacement in (
        ("signed_cutoff_center", {"real": "-3", "imag": "0"}),
        ("finite_radius", "-1"),
        ("radius", "0.125"),
        ("cutoff_remaining_radius", "nan"),
    ):
        value = copy.deepcopy(first)
        value[key] = replacement
        invalid(grids.triple, value)
    wrong = grids.triple(second)[2]
    invalid(grids.check_pair, grids.triple(first)[2], wrong)


def decimal_interval(s):
    mid, sep, err = s.strip("[]").partition(" +/- ")
    return Decimal(mid), Decimal(err if sep else 0)


def distance(row, name, radius):
    x, dx = decimal_interval(row[name]["real"])
    y, dy = decimal_interval(row[name]["imag"])
    v, dv = decimal_interval(row[radius])
    return x, y, dx, dy, v + dv


def interval(a, b):
    x, y, dx, dy, r = a
    u, v, du, dv, s = b

    def norm(x, y):
        return (x * x + y * y).sqrt()

    lower = norm(max(0, abs(x - u) - dx - du), max(0, abs(y - v) - dy - dv)) - r - s
    upper = norm(abs(x - u) + dx + du, abs(y - v) + dy + dv) + r + s
    return lower, upper


def historical():
    x = grids.direct.read(grids.direct.COARSE)["observation"]
    y = grids.direct.qualified(grids.separate.FINE / "formal")[13]
    x.update(signed_cutoff_center=x["tail_center"], cutoff_remaining_radius=x["tail_radius"])
    out = grids.compare(x, y)
    independently_bound(x, y, out)
    return out["relative_change_upper"]


def independently_bound(x, y, out):
    with localcontext() as c:
        c.prec = 80
        a, b = interval(*(distance(row, "center", "radius") for row in (x, y)))
        _, d = interval(
            *(distance(row, "signed_cutoff_center", "cutoff_remaining_radius") for row in (x, y))
        )
        for key, target, direction in (
            ("complex_distance_lower", a, -1),
            ("complex_distance_upper", b, 1),
            ("change_in_grid_increment_upper", d, 1),
            ("relative_change_upper", d / a, 1),
        ):
            estimate, radius = decimal_interval(out[key])
            if direction * (estimate - target) < radius:
                raise ValueError(("Inward bound", key, estimate, target))


def compare_saved(root, report):
    coarse = grids.qualify(root)
    fine = grids.direct.qualified(grids.separate.FINE / "formal")
    comparisons = grids.direct.read(report)["observations"]
    for x, y, item in zip(coarse, fine, comparisons, strict=True):
        if (item["wing_quantity"], item["drive"]) != (x["wing_quantity"], x["drive"]):
            raise ValueError("Wrong comparison order")
        independently_bound(x, y, item)
    return len(comparisons) * 4


if __name__ == "__main__":
    ctx.prec = 192
    synthetic()
    data = {"historical_relative_change_upper": historical(), "rejections": 7}
    if len(sys.argv) == 3:
        data["decimal_checks"] = compare_saved(Path(sys.argv[1]), Path(sys.argv[2]))
    elif len(sys.argv) != 1:
        raise SystemExit("Usage: check_grids.py [DIR COMPARISON_JSON]")
    print(json.dumps(data, indent=2))
