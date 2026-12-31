"""Evaluate the start-edge polynomials before and after the volume QR."""

import json
import sys
from pathlib import Path

import numpy as np
from check import residual, rows
from projected import constraints
from volume_basis import UNIT
from weak import rotate


def start(folder, bk):
    where = {k: i for i, k in enumerate(bk)}
    rounded = np.zeros((len(bk), 1595))
    absolute = np.zeros_like(rounded)
    raw = [{} for _ in bk]
    j = 0
    for panel in range(5):
        with (folder / f"tail-{30 + panel}.fixed").open() as f:
            for line in f:
                pairs = iter(map(int, line.split()))
                for k, value in zip(pairs, pairs, strict=True):
                    cell, term = divmod(k, 3072)
                    s, t = divmod(cell, 4)
                    if t:
                        continue
                    field, xy = divmod(term, 1024)
                    x, y = divmod(xy, 32)
                    sign = 1 if y % 2 else -1
                    for piece in (2 * s, 2 * s - 1) if s else (0,):
                        row = (20 + panel) * 1024 + piece * 128 + field * 32 + x
                        i = where[row]
                        raw[i][j] = raw[i].get(j, 0) + value * sign
                        rounded[i, j] += sign * (value / UNIT)
                        absolute[i, j] += abs(value) / UNIT
                j += 1
    assert j == 1595
    return raw, rounded, absolute


def compare(folder, dest):
    transforms, ak, bk = rows(folder)
    _, first = constraints(folder, "tail", 6)
    raw, rounded, absolute = start(folder, bk)
    lines = (dest / "827.rows").read_text().splitlines()[len(ak) :]
    exact = np.zeros_like(rounded)
    for i, (line, c) in enumerate(zip(lines, raw, strict=True)):
        pairs = iter(map(int, line.split()))
        assert {k: x for k, x in c.items() if x} == dict(zip(pairs, pairs, strict=True))
        for k, x in c.items():
            exact[i, k] = x / UNIT
    index = list(bk).index(23596)
    amp = np.linalg.norm(absolute[index]) / np.linalg.norm(exact[index])
    result = {"cancellation": amp, "bound_rows": len(raw)}
    for name, m in [
        ("first", first),
        ("rounded", rotate(rounded, transforms)),
        ("exact", rotate(exact, transforms)),
    ]:
        out = {"row_delta": np.linalg.norm(m[index] - first[index]) / np.linalg.norm(first[index])}
        for order in ["forward", "reverse"]:
            with np.load(dest / f"{order}.npz") as f:
                out[order] = residual(m, f["inside"], bk)
        result[name] = out
    return result


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1]), Path(sys.argv[2])), indent=2, allow_nan=False))
