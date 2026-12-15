"""Separate amplitude and phase indicators for the existing 12 finite-wing observations."""

import json
import re
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

import reference as frozen
from flint import acb, arb, ctx

REPORT = Path(__file__).with_name("harmonic-circulation.md")
REPORT_SHA = "eb4fee176c5ab4da9a810fac542ab2aa9a82895e55d3d823979e53ebdc333576"
MOTION = {"上下動": "heave", "ピッチ": "pitch"}
COMPONENTS = ("chord", "width", "mixed", "quadrature")


def reported(text):
    found = {}
    for line in text.splitlines():
        if not line.startswith("| 0."):
            continue
        frequency, grid, motion, residual, force, moment = [
            v.strip() for v in line.strip("|").split("|")
        ]
        k = Decimal(frequency)
        if grid != ("M256/N192" if k == Decimal("0.8") else "M128/N192") or not (
            0 <= Decimal(residual.strip("`")) < Decimal("1e-11")
        ):
            raise ValueError("Unexpected grid or residual")
        for name, column in zip(frozen.OBSERVABLES, (force, moment), strict=True):
            key = k, MOTION[motion], name
            if key in found or re.fullmatch(r"0\.[0-9]{9}%", column) is None:
                raise ValueError("Duplicate observation or unexpected precision")
            # The log values were printed in percent with nine decimal places.
            found[key] = (arb(column[:-1]) + arb("1e-9")) / 100
    if len(found) != 12:
        raise ValueError("Incomplete formal report")
    return found


def indicators(amp, theta):
    percent = (100 * amp).upper()
    phase = (theta * 180 / arb.pi()).upper()
    return {
        "amplitude_percent_upper": str(percent),
        "phase_deg_upper": str(phase),
        "amplitude_within_budget": percent < 1,
        "phase_within_budget": phase < arb("0.6"),
    }


def published_limit(combined, uncertainty_limit):
    if not 0 <= combined < 1 or not 0 <= uncertainty_limit < 1:
        raise ValueError("Invalid reference or comparison allowance")
    relative = (combined / (1 - uncertainty_limit)).upper()
    if not relative < 1:
        raise ValueError("Unresolved phase")
    return indicators(relative, relative.asin())


def independent(candidate, reference, uncertainty):
    if not (
        candidate.is_finite()
        and reference.is_finite()
        and uncertainty.is_finite()
        and abs(candidate) > 0
        and abs(reference) > 0
        and 0 <= uncertainty < 1
    ):
        raise ValueError("Invalid harmonic data")
    # Distance of the candidate to the reference disk along the radial direction.
    amp = (abs(abs(candidate) - abs(reference)) / abs(reference) + uncertainty) / (1 - uncertainty)
    angle = abs((candidate / reference).arg()) + uncertainty.asin()
    return indicators(amp, angle)


def complex_word(values):
    x, y = values
    return acb(arb(str(x)), arb(str(y)))


def evaluate():
    inputs = frozen.checked_sources()
    data = json.loads(inputs[frozen.FINAL], parse_float=Decimal)
    if (
        data["rigorous_error_bound"] is not False
        or sha256(REPORT.read_bytes()).hexdigest() != REPORT_SHA
    ):
        raise ValueError("Unexpected verification scope or report")
    measured = reported(REPORT.read_text(encoding="utf-8"))
    results = []
    for row, item in zip(frozen.observations(inputs), data["records"], strict=True):
        key = row["k"], row["motion"], row["observable"]
        reference = complex_word(row["reference_limit"])
        raw = item["absolute_uncertainty_components"]
        if set(raw) != set(COMPONENTS) or any(raw[k] < 0 for k in COMPONENTS):
            raise ValueError("Invalid uncertainty decomposition")
        parts = sum(arb(str(raw[k])) for k in COMPONENTS)
        if not abs(reference) > 0:
            raise ValueError("Unresolved reference")
        stated = arb(str(row["reference_relative_uncertainty"]))
        uncertainty = max(stated.upper(), (parts / abs(reference)).upper())
        if not uncertainty < arb("0.0025"):
            raise ValueError("Reference budget exceeded")
        before = independent(complex_word(row["initial_finite_value"]), reference, uncertainty)
        after = independent(complex_word(row["frozen_finite_value"]), reference, uncertainty)
        product = published_limit(measured[key], arb("0.0025"))
        results.append(
            {
                "k": str(key[0]),
                "motion": key[1],
                "observable": key[2],
                "reference_relative_uncertainty_upper": str(uncertainty),
                "initial_combined_passed": row["initial_passed"],
                "initial_candidate": before,
                "final_candidate": after,
                "reported_product": product,
            }
        )
    return {
        "report_sha256": REPORT_SHA,
        "rigorous_error_bound": False,
        "time_history_checked": False,
        "observations": results,
    }


if __name__ == "__main__":
    ctx.prec = 192
    print(json.dumps(evaluate(), indent=2, sort_keys=True, allow_nan=False))
