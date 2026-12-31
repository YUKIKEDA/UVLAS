"""Check the unresolved 6/7/8 m/s result against its restored spectra."""

import argparse
import sys
from decimal import localcontext
from fractions import Fraction

from check_refinement import D, arg, atan, dec, energy, read_json, require, z


def check(data, status, *, legacy=False, budget_after=None):
    require(budget_after in (None, 1, 2), "expected budget boundary")
    size = budget_after or 3
    require(data["generation"] == len(data["points"]) == size, "saved prefix")
    operation = "execution.budget" if budget_after else "flutter.coverage_unresolved"
    require(status["ok"] is False and status["operation"] == operation, "stop")
    pending = None
    if budget_after:
        pending = {"attempt": size + 1, "parent": size, "branch": 1, "speed_m_s": str(size + 6)}
    require(status["last_accepted"] == size and status["pending_trial"] == pending, "queue")
    require(status["code"] == (12 if budget_after else 9), "failure code")
    require(status["coverage"] == "unresolved", "coverage")
    interval = {"branch": 1, "lower_m_s": "6", "upper_m_s": "8", "last_accepted_m_s": str(size + 5)}
    if not legacy:
        interval["continuation"] = "pending" if budget_after else "reached_upper"
        gaps = ["spectral_range", "physical_eligibility", "growth_uncertainty"]
        if size > 1:
            gaps.append("mode_correspondence")
        if budget_after:
            gaps.append("continuation")
        require(status.get("coverage_gaps") == gaps, "coverage gaps")
    require(status["unresolved_ranges"] == [interval], "range")
    with localcontext() as ctx:
        ctx.prec = 200
        pi = 16 * atan(D(1) / 5) - 4 * atan(D(1) / 239)
        for i, (p, s) in enumerate(zip(data["points"], status["accepted_spectra"], strict=True)):
            trial = {"attempt": i + 1, "parent": i, "branch": 1, "speed_m_s": str(i + 6)}
            require(s["trial"] == trial, "trial")
            require(
                (p["attempt"], p["parent"], p["branch"], p["speed"]) == (i + 1, i, 1, str(i + 6)),
                "saved trial",
            )
            if i + 1 == size:
                require(status["accepted_trial"] == trial, "accepted")
            require(s["step_s"] == data["step"] and data["step"] in ("1/4", "1/8", "1/16"), "step")
            h = dec(Fraction(data["step"]))
            groups = [
                {k: g[k] for k in ("parent", "current", "angle")} for g in p.get("from_parent", [])
            ]
            require(s["displacement_groups"] == groups, "groups")
            require(len(p["roots"]) == 2, "pair")
            for mode, root in zip(p["roots"], s["roots"], strict=True):
                require(root["real"] + root["imag"] == mode["z"], "multiplier")
                require(root["growth_sign"] == "unresolved", "classification")
                m = z(mode)
                if not legacy:
                    x, y = m
                    kind = (
                        "oscillatory"
                        if y
                        else "positive_real"
                        if x > 0
                        else "negative_real"
                        if x < 0
                        else "zero"
                    )
                    require(root.get("multiplier_kind") == kind, "multiplier kind")
                    require(root.get("at_static_boundary") is (x == 1 and not y), "static boundary")
                for key, value in (
                    ("growth_per_s", dec(energy(m)).ln() / (2 * h)),
                    ("angular_frequency_rad_s", arg(m, pi) / h),
                ):
                    lo, hi = map(Fraction, root["principal"][key])
                    require(lo <= Fraction(value) <= hi, key)


def inputs():
    sys.set_int_max_str_digits(11000)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("export")
    parser.add_argument("status")
    parser.add_argument(
        "--legacy", action="store_true", help="read the pre-diagnostic status format"
    )
    parser.add_argument("--budget-after", type=int, choices=(1, 2))
    args = parser.parse_args()
    return read_json(args.export), read_json(args.status), args.legacy, args.budget_after


if __name__ == "__main__":
    data, result, legacy, boundary = inputs()
    check(data, result, legacy=legacy, budget_after=boundary)
    size = len(data["points"])
    print(
        f"verified {size} trials, {2 * size} multipliers, {4 * size} rate intervals and unresolved coverage"
    )
