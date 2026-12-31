"""Compare the two archived status formats against the same saved root data."""

import argparse
import math
from copy import deepcopy

from check_refinement import read_json, require
from check_terminal import check


def same(a, b):
    # JSON booleans must never compare equal to numeric zero or one.
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return (
            isinstance(b, list)
            and len(a) == len(b)
            and all(same(x, y) for x, y in zip(a, b, strict=True))
        )
    return isinstance(a, bool) == isinstance(b, bool) and a == b


def component(raw):
    hi, lo, local, exponent, mapping, solve = raw
    return {
        "center": [hi, lo],
        "local_radius": local,
        "exponent": exponent,
        "mapping_radius_si": mapping,
        "solve_radius_si": solve,
    }


def extensions(mode, root, order):
    pair = root["right_pair"]
    upper = pair["normalization"]["upper"]
    require(
        type(upper) in (int, float) and math.isfinite(upper) and 0 <= upper <= 1e-12,
        "normalization",
    )
    expected = {"order": order, "backward": None}
    for key, value in (("normalization", upper), ("residual", mode["residual_upper"])):
        expected[key] = {"upper": value, "budget": 1e-12, "observation": "1"}
    require(same(pair, expected), "right pair")
    origin, other = mode["origins"]
    require(origin == other, "moment origin")
    endpoint = {"basis": "world", "moment_origin_m": origin}
    for key, raw in zip(("real", "imag"), mode["loads"], strict=True):
        require(len(raw) == 6, "load count")
        endpoint[key] = {
            "force_N": list(map(component, raw[:3])),
            "moment_N_m": list(map(component, raw[3:])),
        }
    require(same(root["next_endpoint"], endpoint), "endpoint")


def compare(data, old, new):
    new = deepcopy(new)
    check(data, old, legacy=True)
    order = {"1/4": 908, "1/8": 948}[data["step"]]
    for point, spectrum in zip(data["points"], new["accepted_spectra"], strict=True):
        for mode, root in zip(point["roots"], spectrum["roots"], strict=True):
            extensions(mode, root, order)
            del root["right_pair"], root["next_endpoint"]
    require(same(new, old), "common status fields")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("export", "old", "new"):
        parser.add_argument(arg)
    args = parser.parse_args()
    compare(read_json(args.export), read_json(args.old), read_json(args.new))
    print("matched common status fields, 6 right pairs and 72 endpoint components")
