"""Reconstruct the archived indicators with 80-place decimals and scalar trigonometry."""

import json
from decimal import Decimal as D
from decimal import localcontext
from math import asin, atan2, degrees

import phase_budget as p
from flint import acb, arb, ctx


def reject(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise AssertionError("Invalid comparison passed")


def check_controls():
    # Equality at the relative amplitude limit after reducing the denominator.
    limit = p.published_limit(arb(399) / 40000, arb(1) / 400)
    assert not limit["amplitude_within_budget"]
    assert limit["phase_within_budget"]
    half = p.published_limit(arb(1) / 2, arb(0))
    assert abs(arb(half["phase_deg_upper"]) - 30) < arb("1e-40")
    across = p.independent(acb(-1000, 1), acb(-1000, -1), arb(0))
    assert abs(float(arb(across["phase_deg_upper"])) - 2 * degrees(atan2(1, 1000))) < 1e-15
    wide = p.independent(acb(102), acb(100), arb(1) / 100)
    assert abs(arb(wide["amplitude_percent_upper"]) - arb(100) / 33) < arb("1e-40")
    reject(p.independent, acb(0), acb(100), arb(0))
    reject(p.independent, acb(1), acb(0), arb(0))
    reject(p.independent, acb(1), acb(1), arb(-1))
    reject(p.published_limit, arb(1) / 2, arb(1) / 2)
    text = p.REPORT.read_text(encoding="utf-8")
    reject(p.reported, text.replace("0.389861402%", "0.3898614%"))
    reject(p.reported, text.replace("M256/N192 | 上下動", "M128/N192 | 上下動"))
    reject(p.reported, text + text)


def equivalent(result, ratio, angle):
    assert abs(D(result["amplitude_percent_upper"].strip("[]").split()[0]) - ratio * 100) < D(
        "1e-44"
    )
    assert abs(float(arb(result["phase_deg_upper"])) - degrees(angle)) < 1e-12


def audit():
    data = p.evaluate()["observations"]
    assert len(data) == 12
    assert [
        (o["k"], o["motion"], o["observable"]) for o in data if not o["initial_combined_passed"]
    ] == [("0.8", "heave", "My"), ("0.8", "pitch", "My")]
    for o in data:
        assert o["reported_product"]["amplitude_within_budget"]
        assert o["reported_product"]["phase_within_budget"]
        assert arb(o["reported_product"]["amplitude_percent_upper"]) < arb("0.892211")
        assert arb(o["reported_product"]["phase_deg_upper"]) < arb("0.511206")
        assert o["initial_candidate"]["amplitude_within_budget"] == o["initial_combined_passed"]
        assert o["initial_candidate"]["phase_within_budget"]
        assert arb(o["final_candidate"]["amplitude_percent_upper"]) < arb("0.888097")
        assert arb(o["final_candidate"]["phase_deg_upper"]) < arb("0.221887")
    # Second reading of the printed percentages in the published order.
    lines = p.REPORT.read_text(encoding="utf-8").splitlines()
    values = [
        D(x.strip().removesuffix("%"))
        for line in lines
        if line.startswith("| 0.")
        for x in line.split("|")[-3:-1]
    ]
    for observed, percent in zip(data, values, strict=True):
        ratio = (percent + D("1e-9")) / D("99.75")
        equivalent(observed["reported_product"], ratio, asin(float(ratio)))
    for name, group in (
        (p.frozen.INITIAL, "initial_candidate"),
        (p.frozen.FINAL, "final_candidate"),
    ):
        records = json.loads((p.frozen.ROOT / name).read_bytes(), parse_float=D)["records"]
        for o, raw in zip(data, records, strict=True):
            assert (D(o["k"]), o["motion"], o["observable"]) == (
                raw["k"],
                raw["motion"],
                raw["observable"],
            )
            x, y = raw["candidate"]
            a, b = raw["reference_limit"]
            m = (a * a + b * b).sqrt()
            e = max(
                sum(raw["absolute_uncertainty_components"].values()),
                raw["reference_relative_uncertainty"] * m,
            )
            ratio = (abs((x * x + y * y).sqrt() - m) + e) / (m - e)
            angle = atan2(abs(a * y - b * x), a * x + b * y) + asin(float(e / m))
            equivalent(o[group], ratio, angle)


if __name__ == "__main__":
    ctx.prec = 192
    with localcontext() as c:
        c.prec = 80
        check_controls()
        audit()
    print("Verified 24 frozen evaluations, 12 reported product indicators and 7 rejections")
