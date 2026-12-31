"""Join adjacent, independently checked refinement pairs through one shared spectrum."""

import argparse
import json
import sys
from itertools import product

from check_refinement import Q, compute, read_json, require, verify


def direction(before, after):
    # Keep interval endpoints exact. Reversal needs strict opposite signs.
    a, b = map(Q, before)
    c, d = map(Q, after)
    require(a <= b and c <= d, "inverted rate bounds")
    if a == b == 0:
        return "unchanged" if c == d == 0 else "departed" if c > 0 or d < 0 else "unresolved"
    if a <= 0 <= b:
        return "unresolved"
    if c == d == 0:
        return "settled"
    if c <= 0 <= d:
        return "unresolved"
    if (a > 0) != (c > 0):
        return "reversed"
    if max(abs(c), abs(d)) < min(abs(a), abs(b)):
        return "shrinking"
    if min(abs(c), abs(d)) > max(abs(a), abs(b)):
        return "growing"
    return "equal" if a == b == c == d else "unresolved"


def repeat_four_rows(middle, repeat):
    # The old comparison used a different Arnoldi order ceiling. The
    # checkpoint payload match is checked separately by compare_four_rows.
    builds = (
        (
            "512bd295d0edf5a11627397ee7a72223511515c4",
            "fb79ea33278b1e4922d8ffd63a3120dee9d9630cae5ffc04f0f8ced28b341a36",
            False,
        ),
        (
            "5f61d9e35fae37d6893850f46c563a7a59f85ad8",
            "46b7d5129291b1b32eaca4fc45ef4fd88de01e2f83067c8504592aefd94e47b2",
            True,
        ),
    )

    def pinned(data, build):
        result = data.copy()
        env = result["environment"] = data["environment"].copy()
        require(result["step"] == "1/8", "middle step")
        commit, source, dirty = build
        require(
            env.pop("commit") == commit
            and env.pop("source_sha256") == source
            and env.pop("uncommitted_changes") is dirty,
            "middle build",
        )
        return json.dumps(result, sort_keys=True, allow_nan=False)

    require(
        pinned(middle, builds[0]) == pinned(repeat, builds[1]),
        "middle spectrum or environment changed",
    )


def paths(first, middle, last, left, right, *, duration, repeat_middle=None):
    if repeat_middle is not None:
        require(not duration, "repeated middle applies only to the archived step series")
        repeat_four_rows(middle, repeat_middle)
    else:
        repeat_middle = middle
    for a, b, pairs in ((first, middle, left), (repeat_middle, last, right)):
        verify(compute(a, b, duration=duration), pairs)

    def index(result):
        return {tuple(p["indices"]): p for p in result["groups"][0]["pairs"]}

    x, y = index(left), index(right)
    result = []
    for i, j, k in product(range(2), repeat=3):
        p, q = x[i, j], y[j, k]
        result.append(
            {
                "roots": [i, j, k],
                "turns": [p["turns"] + (1 if duration else 2) * q["turns"], q["turns"]],
                "growth": direction(p["growth_difference"], q["growth_difference"]),
                "angular": direction(p["delta_rad_s"], q["delta_rad_s"]),
            }
        )
    return {"speed": left["speed"], "paths": result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("first", "middle", "last", "left", "right"):
        parser.add_argument(key, type=read_json)
    parser.add_argument("--duration", action="store_true")
    parser.add_argument("--repeat-middle", type=read_json)
    sys.set_int_max_str_digits(11000)
    print(json.dumps(paths(**vars(parser.parse_args())), indent=2))
