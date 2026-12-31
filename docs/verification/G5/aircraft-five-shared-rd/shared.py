"""Assemble shared strip coefficients from root to tip and compare physical subspaces."""

import json
import sys
from pathlib import Path

import numpy as np
from projected import split

SIZE = 5120


def rows(folder, base, i, order):
    with np.load(folder / f"{base}-{i}-{order}.npz") as f:
        b = f["b"]
        values = np.zeros((2 * SIZE, b.shape[1]))
        values[f["keys"]] = b
        return values[:SIZE], values[SIZE:]


def assembly(folder, base, order):
    main = base == "coupled"
    n = 16 if main else 7
    root = 382 if main else 427
    cross = 448 if main else 496
    last = np.empty((SIZE, 0))
    blocks = []
    logs = []
    for i in range(n):
        bottom, top = rows(folder, base, i, order)
        matrix = np.column_stack([last, bottom])
        matrix = matrix[np.any(matrix != 0, axis=1)]
        rank = cross if i else root
        q, _, gap = split(matrix[::-1] if order else matrix, rank)
        logs.append(
            {
                "rank": rank,
                "variables": q.shape[1],
                "kept": gap[0],
                "next": gap[1],
                "residual": np.max(abs(matrix @ q)),
            }
        )
        m = last.shape[1]
        blocks = [b @ q[:m] for b in blocks] + [q[m:]]
        last = top @ blocks[-1]
    joined = np.vstack(blocks)
    assert joined.shape == (7747 if main else 3745, 645 if main else 342)
    gram = np.max(abs(joined.T @ joined - np.eye(joined.shape[1])))
    core = chord = continuity = 0.0
    previous = np.zeros_like(last)
    for i, b in enumerate(blocks):
        bottom, top = rows(folder, base, i, order)
        continuity = max(continuity, np.max(abs(bottom @ b + previous)))
        previous = top @ b
        with np.load(folder / f"{base}-{i}-{order}.npz") as f:
            core = max(core, float(f["core"]))
            chord = max(chord, np.max(abs(f["chord"] @ b)))
    assert not np.any(previous)
    np.save(folder / f"{base}-{order}.npy", joined)
    return blocks, {"core": core, "chord": chord, "seams": continuity, "gram": gram, "stages": logs}


def angle(folder, base, blocks):
    def lift(i, order):
        with np.load(folder / f"{base}-{i}-{order}.npz") as f:
            return f["seam"] @ blocks[order][i]

    n = len(blocks[0])
    cross = sum(lift(i, 1).T @ lift(i, 0) for i in range(n))
    error = np.zeros_like(cross)
    for i in range(n):
        delta = lift(i, 0) - lift(i, 1) @ cross
        error += delta.T @ delta
    return np.sqrt(np.linalg.eigvalsh(error)[-1])


def run(folder, base):
    records = []
    blocks = []
    for order in range(2):
        b, r = assembly(folder, base, order)
        blocks.append(b)
        records.append(r)
    sine = angle(folder, base, blocks)
    worst = max(r[k] for k in ("core", "chord", "seams", "gram") for r in records)
    return {
        "pass": bool(worst <= 1e-9 and sine <= 1e-6),
        "angle": sine,
        "forward": records[0],
        "reverse": records[1],
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]), sys.argv[2]), indent=2, allow_nan=False))
