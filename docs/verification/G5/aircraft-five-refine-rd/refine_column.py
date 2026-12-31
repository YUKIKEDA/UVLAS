"""Rebuild one column of the private lift by a pointwise projection residual."""

import json
import sys
from unittest.mock import patch

import numpy as np
import sample
from sample import OUT, PG, cells, coupled, evaluate, select, solve


def rebuilt(n, kind):
    corrected = OUT / "correction.npy"
    if kind == "prepare":
        result = evaluate(n)
        residual = np.load(OUT / "16-extended.npy")
        with np.load(PG / "main1.npz") as f:
            d = f["d"].astype(np.longdouble)
        update = solve(d, residual)
        assert len(update) == 1142 and result["bits"] == 64
        np.save(corrected, update)
        result["max_update"] = float(np.max(abs(update)))
        result["linear_residual"] = float(np.linalg.norm(d @ update - residual))
        return result

    update = np.load(corrected)
    count = 0

    def projection(r, b, *, transpose=False):
        nonlocal count
        x = solve(r, b, transpose=transpose)
        if not transpose and len(r) == 1142:
            count += 1
            x += update if kind == "reversed" else -update
        return x

    with patch.object(sample, "solve", projection):
        result = evaluate(n)
    assert count == 1
    return result


if __name__ == "__main__":
    order = int(sys.argv[1])
    select(order)
    with patch.object(cells, "projected", coupled.projected):
        print(json.dumps(rebuilt(order, sys.argv[3]), indent=2, allow_nan=False))
