"""Count the quadrature rows before deciding what to retain for full jets."""

import json
from itertools import product
from unittest.mock import patch

import cells
import coupled
import numpy as np


def count(row):
    pieces = 0
    for p, i, j in product(range(5), range(4), range(4)):
        for left, right in cells.strips(row, p, i, j):
            v = cells.limits(np.array([(left + right) / 2]), row, p, i)
            pieces += 1 + int(np.sum((v[0] < v) & (v < v[-1])))
    return pieces


def sizes(n, patches):
    points = n**2 * sum(patches)
    m = 8 * (n - 9) * 6
    return {
        "points": points,
        "rows": m,
        "Q_bytes": points * m * 24 * 8,
        "R_bytes": points * 24 * 24 * 8,
        "largest_strip_points": max(patches) * n**2,
        "block192_bytes": 192 * (m + 24) * 24 * 8,
    }


if __name__ == "__main__":
    with patch.object(cells, "projected", coupled.projected):
        pieces = [count(row) for row in range(16)]
    print(
        json.dumps({"pieces": pieces, "16": sizes(16, pieces), "18": sizes(18, pieces)}, indent=2)
    )
