"""Use high precision only in the weak left-singular directions."""

import json
import sys
from pathlib import Path

import numpy as np
from projected import angle, constraints, entries
from scipy.linalg import solve_triangular
from volume_basis import UNIT


def fixed(folder, base, i):
    rows = {}
    transforms = []
    count = 0
    for p in range(5):
        prefix = folder / f"{base}-{5 * i + p}"
        with np.load(prefix.with_suffix(".npz")) as f:
            keys = f["keys"]
            transforms.append(f["r"])
        table = {k: [] for k in keys}
        for c, r, x in entries(base, i, p, keys, exact=True):
            table[keys[c]].append((r, round(x * UNIT)))
        with prefix.with_suffix(".fixed").open() as stream:
            for line in stream:
                it = iter(map(int, line.split()))
                for key, v in zip(it, it, strict=True):
                    for row, factor in table[key]:
                        data = rows.setdefault(row, {})
                        data[count] = data.get(count, 0) + factor * v
                count += 1
    assert count == 1595
    ordered = []
    chord = 0
    for k in sorted(rows):
        row = {j: (x + UNIT // 2) // UNIT for j, x in rows[k].items()}
        if any(row.values()):
            ordered.append(row)
            if k < 20480:
                chord += 1
    return ordered, chord, transforms


def rotate(m, transforms):
    pos = 0
    for r in transforms:
        part = m[:, pos : pos + len(r)]
        part[:] = solve_triangular(r.T, part.T, lower=True).T
        pos += len(r)
    return m


def null(rows, transforms, rank):
    m = np.zeros((len(rows), 1595))
    for j, row in enumerate(rows):
        for k, v in row.items():
            m[j, k] = v / UNIT
    scale = np.linalg.norm(m, axis=1)
    assert np.all(scale > 0)
    m /= scale[:, None]
    u, s, vt = np.linalg.svd(rotate(m, transforms), full_matrices=len(rows) < 1595)
    strong = min(rank, int(np.count_nonzero(s > s[0] * np.sqrt(np.finfo(float).eps))))
    need = rank - strong
    if not need:
        return vt[rank:].T.copy(), [strong, s[rank - 1], s[rank]]
    space = vt[strong:].T
    tests = u[:, strong : strong + 2 * need].T
    assert len(tests) == 2 * need
    new = []
    for direction in tests:
        residual = [0] * 1595
        for weight, row in zip(direction / scale, rows, strict=True):
            value = round(float(weight) * (1 << 160))
            for k, x in row.items():
                residual[k] += x * value
        new.append([v / (UNIT << 160) for v in residual])
    refine = rotate(np.array(new), transforms) @ space
    _, d, z = np.linalg.svd(refine, full_matrices=True)
    return space @ z[need:].T, [strong, d[need - 1], d[need]]


def spaces(data, chord, transforms, *, r, t, a, b, reverse):
    first = data[:chord]
    if reverse:
        first = first[::-1]
        data = data[::-1]
    all_space, info = null(first, transforms, r)
    internal, info2 = null(data, transforms, r + t)
    q, _ = np.linalg.qr(all_space.T @ internal, mode="complete")
    boundary = all_space @ q[:, internal.shape[1] :]
    both = np.column_stack([internal, boundary])
    error = max(np.max(abs(a @ both)), np.max(abs(b @ internal)))
    gram = np.max(abs(both.T @ both - np.eye(both.shape[1])))
    return internal, boundary, {"residual": error, "gram": gram, "chord": info, "edge": info2}


def trial(folder, base, i):
    _, r, _, _, t, _ = map(int, (folder / f"{base}-rank.log").read_text().splitlines()[i].split())
    a, b = constraints(folder, base, i)
    data, chord, transforms = fixed(folder, base, i)
    assert (chord, len(data) - chord) == (len(a), len(b))
    inside, boundary, forward = spaces(data, chord, transforms, r=r, t=t, a=a, b=b, reverse=False)
    other, seam, reverse = spaces(data, chord, transforms, r=r, t=t, a=a, b=b, reverse=True)
    report = {
        "forward": forward,
        "reverse": reverse,
        "inside": angle(inside, other),
        "boundary": angle(boundary, seam),
    }
    print(base, i, report, flush=True)
    (folder / f"{base}-{i}.weak").write_text(json.dumps(report, allow_nan=False) + "\n")


if __name__ == "__main__":
    trial(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
