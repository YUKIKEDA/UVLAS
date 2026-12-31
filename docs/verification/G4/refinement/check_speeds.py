"""Verify the accepted 6, 7 and 8 m/s prefix and the loads at adjacent speeds."""

import json
import sys
from decimal import localcontext
from fractions import Fraction

from check_refinement import (
    D,
    arg,
    atan,
    compare_fields,
    dec,
    energy,
    read_json,
    require,
    verify,
    z,
)


def inspect(data):
    points = data["points"]
    require(2 <= len(points) <= 3 and data["generation"] == len(points), "generation")
    require(data["mac"] == "0" and data["angle"] == "1", "policy")
    require(data["step"] in ("1/4", "1/8", "1/16"), "step")
    records = []
    with localcontext() as ctx:
        ctx.prec = 200
        h = dec(Fraction(data["step"]))
        pi = 16 * atan(D(1) / 5) - 4 * atan(D(1) / 239)
        for i, point in enumerate(points):
            require(
                point["attempt"] == i + 1
                and point["branch"] == 1
                and point["speed"] == str(i + 6)
                and point["parent"] == i,
                "trial",
            )
            root, other = point["roots"]
            for mode in (root, other):
                require(mode["stamp"][2] == i + 1, "root generation")
                require(0 <= mode["residual_upper"] <= 1e-12, "residual")
            multiplier = z(root)
            record = {
                "speed": point["speed"],
                "principal_hz": float(abs(arg(multiplier, pi)) / (2 * pi * h)),
                "growth": float(dec(energy(multiplier)).ln() / (2 * h)),
            }
            if i:
                previous = points[i - 1]
                result = {"speed": previous["speed"], "groups": point["from_parent"]}
                expected = compare_fields(previous, point, h, refinement=False)
                record["edge"] = verify(expected, result, refinement=False)
            else:
                require("from_parent" not in point, "seed edge")
            records.append(record)
    return records


if __name__ == "__main__":
    sys.set_int_max_str_digits(11000)
    print(json.dumps(inspect(read_json(sys.argv[1])), indent=2, allow_nan=False))
