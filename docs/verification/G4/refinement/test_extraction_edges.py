"""Analytic four-column checks and mutations of the two saved synthetic speed edges."""

import sys
from copy import deepcopy

from check_extraction_edges import angle, inspect
from check_refinement import Q, read_json, require


def rejected(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("unexpected acceptance")


def analytic():
    e = [[Q(i == j) for i in range(5)] for j in range(5)]

    def modes(a, b, c, d):
        return [[a, b, a, b], [c, d, c, d]]

    basis = modes(*e[:4])
    require(angle(basis, modes(e[3], e[2], e[0], e[1])) == "within", "permutation")
    for y, verdict in [(1, "within"), (2, "exceeds")]:
        # tan(theta) = y, independently of the other three columns.
        tilted = modes(*e[:3], [Q(0), Q(0), Q(0), Q(1), Q(y)])
        require(angle(basis, tilted) == angle(tilted, basis) == verdict, "rotation")
    singular = modes(*e[:3], e[2])
    rejected(lambda: angle(singular, basis))
    rejected(lambda: angle(basis, singular))


def mutations(data, size):
    require(inspect(data, True) == [(6, 7, "within", size**2)], "baseline")

    def change(path, value):
        trial = deepcopy(data)
        node = trial
        for part in path[:-1]:
            node = node[part]
        require(node[path[-1]] != value, "no change")
        node[path[-1]] = value
        rejected(lambda: inspect(trial, True))

    group = ["points", 1, "from_parent", 0]
    change(["points", 1, "parent"], 0)
    change(["points", 0, "roots", 0, "stamp", 2], 2)
    change(["points", 1, "roots", -1, "vector"], [])
    change([*group, "parent", -1], 0)
    change([*group, "current", 0], size - 1)
    change([*group, "angle"], "exceeds")
    change([*group, "pairs", -1, "indices"], [0, 0])
    for i in range(size**2):
        for channel in ("force", "moment"):
            change([*group, "pairs", i, channel, "mac"], ["-1", "-1"])
    return 7 + 2 * size**2


if __name__ == "__main__":
    sys.set_int_max_str_digits(11000)
    analytic()
    print(
        "rejected",
        sum(mutations(read_json(p), n) for p, n in zip(sys.argv[1:], (2, 4), strict=True)),
    )
