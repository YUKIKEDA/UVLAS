"""Count structural pairs before any global basis transformation."""

import json
from pathlib import Path

import numpy as np


def support(n, degree):
    mask = np.zeros((n * degree + 1,) * 2, dtype=bool)
    for i in range(n):
        index = slice(i * degree, (i + 1) * degree + 1)
        mask[index, index] = True
    return mask


def estimate():
    span = support(32, 4)[1:, 1:]
    chord = support(6, 6)
    depths = np.full(len(chord), 3)
    depths[12:25] = 2
    n = 3 * (len(span) * sum(map(int, depths)) - 16)
    bounds = json.loads(Path("../spar-overlap-rd/bounds.json").read_text())
    fixed = next(row for row in bounds if row["root_fixed"])
    dofs = [n + fixed["beam"] + pg for pg in fixed["pg_bounds"]]
    bound = int(span.sum()) * int(depths @ chord @ depths) * 9
    return {
        "auxiliary": n,
        "wing": dofs,
        "one_dense_gib": [8 * k**2 / 2**30 for k in dofs],
        "auxiliary_pairs_upper": bound,
        "auxiliary_values_upper_mib": 8 * bound / 2**20,
        "auxiliary_patches": 32 * 6,
    }


if __name__ == "__main__":
    print(json.dumps(estimate(), indent=2))
