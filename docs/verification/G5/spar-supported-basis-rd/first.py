"""Recover the weak constraints by combining the original fixed-point rows."""

import numpy as np
from accurate import UNIT
from scipy.linalg import solve


def read(work, row):
    rows = {}
    offset = 0
    transforms = []
    for p in range(4):
        idx = 4 * row + p
        transform = np.load(work / f"{idx}.map.npy")
        transforms.append(transform)
        with (work / f"{idx}.wide").open() as f:
            for j, line in enumerate(f):
                words = iter(map(int, line.split()))
                for k, x in zip(words, words, strict=True):
                    rows.setdefault(k, []).append((offset + j, x))
        offset += len(transform)
    return list(rows.values()), transforms


def rotate(a, transforms):
    offset = 0
    for transform in transforms:
        z = a[:, offset : offset + len(transform)]
        z[:] = solve(transform.T, z.T).T
        offset += len(transform)
    return a


def projected(work, row):
    rows, transforms = read(work, row)
    a = np.zeros((len(rows), 1270))
    for i, entries in enumerate(rows):
        for k, v in entries:
            a[i, k] = v / UNIT
    scale = np.linalg.norm(a, axis=1)
    u, s, vt = np.linalg.svd(rotate(a / scale[:, None], transforms), full_matrices=False)
    tail = vt[647:].T
    tests = u[:, 647:655].T
    probe = []
    for direction in tests:
        product = [0] * 1270
        for weight, entries in zip(direction / scale, rows, strict=True):
            multiplier = round(float(weight) * (1 << 160))
            for k, v in entries:
                product[k] += multiplier * v
        probe.append([x / (UNIT << 160) for x in product])
    clean = rotate(np.array(probe), transforms) @ tail
    _, singular, right = np.linalg.svd(clean)
    space = tail @ right[4:].T
    return space, s[646], s[647], s[650], s[651], singular[3], singular[4]
