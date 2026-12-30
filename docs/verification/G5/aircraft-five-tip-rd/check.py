"""Tail-tip reconstruction and residual tests in the original polynomial rows."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from projected import angle, constraints, entries, split
from volume_basis import UNIT
from weak import rotate


def rows(folder):
    keys = set()
    transforms = []
    for p in range(5):
        with np.load(folder / f"tail-{30 + p}.npz") as f:
            keys.update(k for _, k, _ in entries("tail", 6, p, f["keys"]))
            transforms.append(f["r"])
    return (
        transforms,
        np.array(sorted(k for k in keys if k < 20480)),
        np.array(sorted(k for k in keys if k >= 20480)),
    )


def recover(work, transforms, n, order):
    path = work / f"{n}-{order}.ech"
    data = np.zeros((n, 1595))
    seen = set()
    with path.open() as f:
        for i, line in enumerate(f):
            words = line.split()
            pivot = int(words[0])
            assert pivot not in seen
            seen.add(pivot)
            pairs = iter(words)
            for j, x in zip(pairs, pairs, strict=True):
                data[i, int(j)] = float(x)
            assert data[i, pivot] == 1
    assert len(seen) == n and np.isfinite(data).all()
    q, _, gap = split(rotate(data, transforms), n)
    last, rest = map(int, path.with_suffix(".gap").read_text().split())
    return q, {
        "last": last / UNIT,
        "remaining": rest / UNIT,
        "singular": gap[0],
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }


def residual(a, q, keys):
    assert len(keys) == a.shape[0]
    r = abs(a @ q)
    norms = np.linalg.norm(a, axis=1)
    den = norms[:, None] * np.linalg.norm(q, axis=0)
    assert np.all(r[den == 0] == 0)
    rel = np.divide(r, den, out=np.zeros_like(r), where=den != 0)
    i, j = map(int, np.unravel_index(np.argmax(rel), r.shape))
    return {
        "absolute": r.max(),
        "relative": rel[i, j],
        "frobenius": np.linalg.norm(r) / (np.linalg.norm(a) * np.linalg.norm(q)),
        "min_row_norm": norms.min(),
        "max_row_norm": norms.max(),
        "peak_key": int(keys[i]),
        "degree": int(keys[i] % 32),
        "row_norm": norms[i],
        "column": j,
        "peak_absolute": r[i, j],
    }


def passed(record):
    return record["gram"] <= 1e-9 and all(
        record[side][key] <= 1e-9
        for side in ["chord", "start"]
        for key in ["absolute", "relative", "frobenius"]
    )


def check(folder, work):
    a, b = constraints(folder, "tail", 6)
    transforms, ak, bk = rows(folder)
    all_bases = []
    result = {}
    for order, name in enumerate(["forward", "reverse"]):
        space, first = recover(work, transforms, 400, order)
        inner, second = recover(work, transforms, 827, order)
        v, _ = np.linalg.qr(space.T @ inner, mode="complete")
        seam = space @ v[:, inner.shape[1] :]
        all_bases.append((inner, seam))
        assert inner.shape == (1595, 768) and seam.shape == (1595, 427)
        both = np.column_stack([inner, seam])
        gram = np.max(abs(both.T @ both - np.eye(1195)))
        record = {
            "400": first,
            "827": second,
            "gram": gram,
            "chord": residual(a, both, ak),
            "start": residual(b, inner, bk),
        }
        record["pass"] = bool(passed(record))
        result[name] = record
        np.savez(work / f"{name}.npz", inside=inner, boundary=seam)
    f, r = all_bases
    result["inner_angle"] = angle(f[0], r[0])
    result["boundary_angle"] = angle(f[1], r[1])
    result["same_400"] = result["forward"]["400"]["sha256"] == result["reverse"]["400"]["sha256"]
    result["same_827"] = result["forward"]["827"]["sha256"] == result["reverse"]["827"]["sha256"]
    result["pass"] = bool(
        result["forward"]["pass"]
        and result["reverse"]["pass"]
        and max(result["inner_angle"], result["boundary_angle"]) <= 1e-6
    )
    bad = f[0][:, :1].copy()
    row = b[np.argmax(np.linalg.norm(b, axis=1))]
    bad[:, 0] += row / np.linalg.norm(row)
    result["mutation"] = residual(b, bad, bk)
    assert result["mutation"]["relative"] > 0.1
    return result


if __name__ == "__main__":
    print(json.dumps(check(Path(sys.argv[1]), Path(sys.argv[2])), indent=2, allow_nan=False))
