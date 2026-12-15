"""Independent integer geometry, archived comparisons and rejection controls."""

from copy import deepcopy
from decimal import Decimal as D
from decimal import localcontext
from math import asin, degrees

import separate as s
from flint import acb, arb, ctx


def must_fail(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError("Invalid data accepted")


def close(value, exact):
    if not abs(arb(value) - exact) < arb("1e-40"):
        raise AssertionError((value, exact))


def chain(*points):
    return s.bounds(points[:-1], points[-1])


def controls():
    origin = acb(0), arb(0)
    fixed = acb(100), arb(0)

    def point(n):
        return acb(n), arb(0)

    # The first and last values are identical; cancelling the legs would give zero.
    reverse = chain(point(99), point(101), fixed, fixed, point(99), point(-1))
    close(reverse["distance_upper"], 4)
    assert (
        not reverse["within_fixed_grid_comparison_budget"]
        and reverse["additional_radius_lower"] is None
    )
    half = chain(point(50), fixed, fixed, fixed, fixed, origin)
    close(half["phase_degrees_upper"], 30)
    # A 3-4-5 triangle and disjoint disks give an exact positive lower endpoint.
    lo, hi = s.gap((acb(3, 4), arb(2)), (acb(0), arb(1)))
    close(lo, 2)
    close(hi, 8)
    one = acb(100), arb(1)
    two = acb(100), arb(2)
    stress = chain(two, one, one, one, two, (acb(0), arb(1)))
    close(stress["relative_amplitude_percent_upper"], arb(800) / 98)
    close(stress["terms"]["wake"]["upper"], 1)
    equal = chain(fixed, fixed, fixed, fixed, fixed, origin)
    close(equal["additional_radius_lower"], arb(100) / 101)
    assert equal["within_fixed_grid_comparison_budget"]
    must_fail(chain, fixed, fixed, fixed, fixed, origin, origin)
    must_fail(chain, fixed, fixed, fixed, fixed, fixed, point(1))
    must_fail(chain, fixed, fixed, fixed, fixed, fixed, (acb(0), arb(-1)))
    must_fail(chain, origin, fixed, fixed, fixed, fixed, origin)
    body = s.direct.read(s.COARSE / "positive-observations.json")
    must_fail(s.coarse_rows, body, 0.0)
    for mutated in (body["observations"][:-1], body["observations"][::-1]):
        bad = deepcopy(body)
        bad["observations"] = mutated
        must_fail(s.coarse_rows, bad, 1e-5)


def decimal_box(value):
    fields = value.strip("[]").split(" +/- ")
    return D(fields[0]), D(fields[1]) if len(fields) == 2 else D(0)


def distance(row, center, width):
    # Center as displayed in the archive. Bound its serialization error
    # by the sum of the two component widths.
    x, dx = decimal_box(row[center]["real"])
    y, dy = decimal_box(row[center]["imag"])
    r, dr = decimal_box(row[width])
    return x, y, r, dx + dy + dr


def product_disk(key):
    wing, quantity = key[0].split("_")
    raw = s.direct.read(s.direct.PRODUCT)
    data = raw["drives"][s.direct.DRIVES.index(key[1])]["loads"][("main", "tail").index(wing)][
        quantity
    ]
    center = []
    square = D(0)
    for hi, lo, r, e in data:
        unit = D(2) ** e
        center.append((D(hi) + D(lo)) * unit)
        square += (D(r) * unit) ** 2
    return center[0], center[1], square.sqrt()


def audit():
    key = ("tail_My", "main-pitch")
    with ctx.workprec(96):
        assert s.direct.product()[key][0].imag.rad() > 0
        legacy = s.evaluate()["observations"]
    assert s.direct.product()[key][0].imag.rad() == 0
    outputs = s.evaluate()["observations"]
    changed = [
        abs(arb(x["terms"]["product"]["upper"]) - arb(y["terms"]["product"]["upper"]))
        for x, y in zip(legacy, outputs, strict=True)
    ]
    assert s.KEYS[13] == key and all(changed[13] > v for i, v in enumerate(changed) if i != 13)
    positive = s.direct.read(s.COARSE / "positive-observations.json")["observations"]
    coarse = s.direct.read(s.COARSE / "ideal-observations.json")["observations"]
    old = s.direct.read(s.COARSE / "product-u.json")["observations"]
    previous = {(row["wing_quantity"], row["drive"]): row for row in old}
    fine = s.direct.read(s.FINE / "formal/actions/observations.json")["observations"]
    assert len(outputs) == 16
    with localcontext() as context:
        context.prec = 80
        for row, original, pos, base, ref in zip(
            outputs, legacy, positive, coarse, fine, strict=True
        ):
            key = row["wing_quantity"], row["drive"]
            known = previous[key]
            terms = row["terms"]
            for name, source in (("product", "product_vs_positive"), ("core", "positive_vs_ideal")):
                assert abs(
                    arb(original["terms"][name]["upper"]) - arb(known[source]["absolute_upper"])
                ) < arb("1e-20")
            px, py, pr = product_disk(key)
            mx, my, mr, me = distance(pos, "center", "absolute_radius")
            x, y, r, e = distance(base, "center", "absolute_radius")
            a, b, u, f = distance(ref, "finite_center", "finite_radius")
            h, k, q, g = distance(ref, "signed_cutoff_center", "cutoff_remaining_radius")
            for name, length, width, error in (
                ("product", ((px - mx) ** 2 + (py - my) ** 2).sqrt(), pr + mr, me),
                ("core", ((mx - x) ** 2 + (my - y) ** 2).sqrt(), mr + r, me + e),
                ("grid", ((a - x) ** 2 + (b - y) ** 2).sqrt(), r + u, e + f),
                ("wake", (h * h + k * k).sqrt(), q, g),
            ):
                lower = decimal_box(terms[name]["lower"])[0]
                upper = decimal_box(terms[name]["upper"])[0]
                assert D(0) <= lower <= max(D(0), length - width) + D("1e-25")
                assert (
                    length + width - D("1e-25") <= upper <= length + width + 2 * error + D("1e-25")
                )
            assert row["grid_exceeds_other_terms"] and row["within_fixed_grid_comparison_budget"]
            other = sum(arb(terms[k]["upper"]) for k in ("product", "core", "wake"))
            assert arb(terms["grid"]["lower"]) > arb("6.8") * other
            for name, limit in zip(
                ("product", "core", "grid", "wake"),
                ("0.021594", "0.043511", "0.717703", "0.006223"),
                strict=True,
            ):
                assert arb(terms[name]["percent_upper"]) < arb(limit)
            assert arb(row["relative_amplitude_percent_upper"]) < arb("0.78488")
            assert arb(row["phase_degrees_upper"]) < arb("0.44971")
            assert arb(row["additional_radius_lower"]) > 0
            total = sum(decimal_box(t["upper"])[0] for t in terms.values())
            mag = decimal_box(row["reference_magnitude_lower"])[0]
            assert abs(total - decimal_box(row["distance_upper"])[0]) < D("1e-45")
            assert (
                abs(degrees(asin(float(total / mag))) - float(arb(row["phase_degrees_upper"])))
                < 1e-14
            )


if __name__ == "__main__":
    ctx.prec = 192
    controls()
    audit()
    print("Verified all four terms, their sum and the phase bound for 16 observations")
