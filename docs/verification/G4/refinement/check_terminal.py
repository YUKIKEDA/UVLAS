"""Check the unresolved 6/7/8 m/s result against its restored spectra."""

import sys
from decimal import localcontext
from fractions import Fraction

from check_refinement import D, arg, atan, dec, energy, read_json, require, z


def check(data, status):
    require(data["generation"] == len(data["points"]) == 3, "three points")
    require(status["ok"] is False and status["operation"] == "flutter.coverage_unresolved", "stop")
    require(status["last_accepted"] == 3 and status["pending_trial"] is None, "queue")
    require(status["code"] == 9, "failure code")
    require(status["coverage"] == "unresolved", "coverage")
    require(
        status["unresolved_ranges"]
        == [{"branch": 1, "lower_m_s": "6", "upper_m_s": "8", "last_accepted_m_s": "8"}],
        "range",
    )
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
                for key, value in (
                    ("growth_per_s", dec(energy(m)).ln() / (2 * h)),
                    ("angular_frequency_rad_s", arg(m, pi) / h),
                ):
                    lo, hi = map(Fraction, root["principal"][key])
                    require(lo <= Fraction(value) <= hi, key)


if __name__ == "__main__":
    sys.set_int_max_str_digits(11000)
    check(read_json(sys.argv[1]), read_json(sys.argv[2]))
    print("verified 3 trials, 6 multipliers, 12 rate intervals and unresolved coverage")
