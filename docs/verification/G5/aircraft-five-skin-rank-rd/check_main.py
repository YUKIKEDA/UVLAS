"""Check the main skin mass with the beam and internal verticals held still."""

import json
import os
from pathlib import Path

import join
import numpy as np
from domain import quadrature
from factor import OUT


def inspect():
    rows = [
        json.loads(s) for k in (0, 8) for s in (OUT / f"main{k}.jsonl").read_text().splitlines()
    ]
    assert [r["row"] for r in rows] == list(range(16))
    direct = json.loads(Path("../aircraft-five-assembly-rd/fields.json").read_text())
    surface = np.array(direct["skin"]["direct"])[1:, 1:].sum()
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as f:
        skin = join.Skin(f)
    skin.nodes[:32] = 0.0
    vertical = 0.0
    for m in join.members():
        for i in range(m.count):
            grid = quadrature(m, i)
            xy, idx = np.unique(
                np.column_stack(m.horizontal(grid[3], grid[2])), axis=0, return_inverse=True
            )
            _, v, _ = skin.surface(*xy.T)
            vertical += grid[5] @ np.sum(v[idx] ** 2, axis=1)
    reference = surface + vertical
    value = sum(r["work"] for r in rows)
    error = abs(value - reference) / (1e-9 + 1e-5 * abs(reference))
    return {
        "rows": rows,
        "surface": surface,
        "vertical": vertical,
        "work": value,
        "direct": reference,
        "ratio": error,
    }


if __name__ == "__main__":
    data = inspect()
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(bool(data["ratio"] > 1))
