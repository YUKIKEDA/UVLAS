"""Check the unresolved 6/7/8 m/s result against its restored spectra."""

import argparse
import sys
from decimal import localcontext
from fractions import Fraction

from check_refinement import D, arg, atan, dec, energy, read_json, require, z


def check(data, status, *, legacy=False):
    require(data["generation"] == len(data["points"]) == 3, "three points")
    require(status["ok"] is False and status["operation"] == "flutter.coverage_unresolved", "stop")
    require(status["last_accepted"] == 3 and status["pending_trial"] is None, "queue")
    require(status["code"] == 9, "failure code")
    require(status["coverage"] == "unresolved", "coverage")
    interval = {"branch": 1, "lower_m_s": "6", "upper_m_s": "8", "last_accepted_m_s": "8"}
    if not legacy:
        interval["continuation"] = "reached_upper"
        require(
            status.get("coverage_gaps")
            == [
                "spectral_range",
                "physical_eligibility",
                "growth_uncertainty",
                "mode_correspondence",
            ],
            "coverage gaps",
        )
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
            if i == 2:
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
    args = parser.parse_args()
    return read_json(args.export), read_json(args.status), args.legacy


if __name__ == "__main__":
    data, result, legacy = inputs()
    check(data, result, legacy=legacy)
    print("verified 3 trials, 6 multipliers, 12 rate intervals and unresolved coverage")
