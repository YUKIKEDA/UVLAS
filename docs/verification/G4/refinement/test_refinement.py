"""Mutation checks for the G4 exported comparison. Pass the directory of JSON files."""

import sys
from copy import deepcopy
from decimal import Decimal as D
from decimal import localcontext
from pathlib import Path

from check_refinement import atan, compute, read_json, require, verify


def main(path, *, duration=False):
    sys.set_int_max_str_digits(11000)
    with localcontext() as ctx:
        ctx.prec = 100
        require(
            abs(
                atan(D(1)) * 4
                - D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
            )
            < D("1e-74"),
            "atan(1)",
        )
    c = read_json(path / ("2.json" if duration else "coarse-1.json"))
    f = read_json(path / ("3.json" if duration else "fine-1.json"))
    b = read_json(path / ("duration-23.json" if duration else "bounded-pairs-1.json"))

    def checked(left, right):
        return compute(left, right, duration=duration)

    expected = checked(c, f)
    summary = verify(expected, b)
    require(summary["angle_rad"] < 0.001 and len(summary["pairs"]) == 4, "angle")
    count = 0

    def reject(call):
        nonlocal count
        try:
            call()
        except ValueError:
            count += 1
        else:
            raise AssertionError("mutation escaped")

    if duration:
        reject(lambda: checked(f, c))
        reject(lambda: checked(c, c))
        reject(lambda: checked(c, {**f, "case_digest": c["case_digest"]}))
        reject(lambda: checked(c, {**f, "si_digest": c["si_digest"]}))
        reject(lambda: compute(c, f))
    for left, right in (("1/4", "1/16"), ("1/8", "1/8"), ("1/8", "1/4"), ("1/16", "1/32")):
        reject(lambda left=left, right=right: checked({**c, "step": left}, {**f, "step": right}))
    for index in range(4):
        for key in (
            "coarse_hz",
            "fine_hz",
            "delta_rad_s",
            "growth_difference",
            "turns",
        ):
            data = deepcopy(b)
            row = data["groups"][0]["pairs"][index]
            row[key] = 1 if key == "turns" else ["0", "0"]
            reject(lambda data=data: verify(expected, data))
        for channel in ("force", "moment"):
            for key in ("mac", "real", "imag"):
                for endpoint in range(2):
                    data = deepcopy(b)
                    data["groups"][0]["pairs"][index][channel][key][endpoint] = "0"
                    reject(lambda data=data: verify(expected, data))
    data = deepcopy(b)
    data["groups"][0]["pairs"].pop()
    reject(lambda: verify(expected, data))
    data = deepcopy(b)
    data["groups"][0]["angle"] = "exceeds"
    reject(lambda: verify(expected, data))
    data = deepcopy(f)
    data["points"][0]["speed"] = "7"
    reject(lambda: checked(c, data))
    data = deepcopy(f)
    data["points"][0]["roots"][1]["origins"][1][0][1] = 2**-90
    reject(lambda: checked(c, data))
    print("Real comparison passed. Mutations rejected:", count)


if __name__ == "__main__":
    if sys.argv[2:] not in ([], ["--duration"]):
        raise SystemExit("usage: test_refinement.py DIRECTORY [--duration]")
    main(Path(sys.argv[1]), duration=bool(sys.argv[2:]))
