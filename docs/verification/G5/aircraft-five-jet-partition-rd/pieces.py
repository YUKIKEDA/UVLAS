"""Reuse the fixed field and stress checks with a different physical partition."""

import inspect
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
import rib_cells
import subcells
import web_action

OUT = Path(os.environ["JET_PART"])


def run(n, first, step, end):
    records = []

    def build(m, i):
        blocks = rib_cells.rib(m, i, n) if m.mid else subcells.web(m, i, n)
        parts = [subcells.volume(m, i, n, p) for p in blocks]
        grid = np.concatenate(parts, axis=1)
        rec = {
            "y": m.mid,
            "part": m.part,
            "panel": i,
            "pieces": len(parts),
            "mass": float(np.sum(grid[-1])),
        }
        print(json.dumps(rec, allow_nan=False), flush=True)
        records.append(rec)
        return grid

    source = inspect.getsource(web_action.main)
    original = 'which = [0, 19] if mode == "pilot" else range(int(mode), 44, 4)'
    assert source.count(original) == 1
    scope = dict(vars(web_action), quadrature=build, OUT=OUT, sequence=range(first, end, step))
    exec(source.replace(original, "which = sequence"), scope)
    stem = f"{n}-{first}"
    with patch.object(web_action, "quadrature", build):
        scope["main"](stem)
    assert len(records) == len(range(first, end, step)) and records
    (OUT / f"{stem}.json").write_text(json.dumps(records, indent=2, allow_nan=False))


if __name__ == "__main__":
    run(int(sys.argv[1]), *map(int, sys.argv[3:]))
