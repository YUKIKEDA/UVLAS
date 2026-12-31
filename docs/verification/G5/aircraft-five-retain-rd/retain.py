"""Check whether the end can be imposed as independent boundary values."""

import json
import sys
from pathlib import Path

import numpy as np
from lift import native
from recover import reduce


def trial(strip, whole, order):
    q, stats = reduce(strip, whole, order)
    assert stats["ratio"] <= 1e-9
    end = native(strip, "coupled", 0)[520:]
    s = np.linalg.svd(end @ q[:1595], full_matrices=False)[1]
    return {
        "last": s[108],
        "next": s[109],
        "gap": s[109] / s[108],
        "condition": s[0] / s[108],
        "pass": bool(s[109] / s[108] <= 1e-9 and s[0] / s[108] <= 1e8),
    }


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    orders = [trial(*map(Path, sys.argv[1:]), i) for i in range(2)]
    print(json.dumps(orders, indent=2, allow_nan=False))
