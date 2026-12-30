"""Select exact independent global boundary columns, then condition before binary64."""

import json
import sys
from functools import cache
from pathlib import Path

import numpy as np
from interface import read
from shared import compare, trial
from volume import extract

P = 2147483647


def accept(col, bank, reverse):
    x = {k: v % P for k, v in col.items() if v % P}
    while x:
        k = max(x) if reverse else min(x)
        if k not in bank:
            inv = pow(x[k], -1, P)
            bank[k] = {j: v * inv % P for j, v in x.items()}
            return True
        a = x[k]
        for j, b in bank[k].items():
            value = (x.get(j, 0) - a * b) % P
            if value:
                x[j] = value
            else:
                x.pop(j, None)
    return False


@cache
def select(work, reverse):
    path = output / f"{reverse}.chosen"
    bank = {}
    groups = [(i, n) for n in (1, 2, 3) for i in range(17 - n)]
    with path.open("w") as out:
        for i, n in groups[::-1] if reverse else groups:
            for row in read(work / f"{i}-{n}-{reverse}.common"):
                col = {k + 104 * i: v for k, v in row.items()}
                if accept(col, bank, reverse):
                    print(" ".join(f"{k} {v}" for k, v in col.items()), file=out)
    if len(bank) != 468:
        raise ValueError("unconfirmed global rank")
    ids, data = extract(path, 768)
    matrix = np.zeros((1976, 468))
    matrix[ids] = data
    q, r = np.linalg.qr(matrix, mode="reduced")
    stats = {"rank": len(bank), "condition": float(np.linalg.cond(r))}
    return np.vstack([np.zeros((104, 468)), q]), stats


if __name__ == "__main__":
    src, work, output = map(Path, sys.argv[1:])
    results = [trial(src, work, output, i, select) for i in (0, 1)]
    angle = compare(output, work, select)
    verified = angle["upper"] <= 1e-6 and all(
        rec["raw"]["verified"] and rec["orthogonal"]["verified"] for rec in results
    )
    print(
        json.dumps(
            {"results": results, "angle": angle, "verified": verified}, indent=2, allow_nan=False
        )
    )
    raise SystemExit(not verified)
