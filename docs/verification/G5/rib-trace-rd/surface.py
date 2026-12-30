"""Exact lower bounds for a polynomial trace on the A5-04 offset skin."""

import json
from math import isqrt
from random import Random

import numpy as np

POWERS = [(a, b, c) for c in range(3) for a in range(19) for b in range(19 - a)]


def rank(a, p):
    i = 0
    for col in a.T:
        nz = np.flatnonzero(col[i:])
        if len(nz) == 0:
            continue
        k = i + nz[0]
        a[[i, k]] = a[[k, i]]
        a[i] = a[i] * pow(int(col[i]), -1, p) % p
        a[i + 1 :] = (a[i + 1 :] - col[i + 1 :, None] * a[i]) % p
        i += 1
    return i


def image(p, web):
    if p % 4 != 3 or any(p % j == 0 for j in range(2, isqrt(p) + 1)):
        raise ValueError("expected a prime congruent to 3 modulo 4")
    random = Random(470)

    def frac(u, v):
        return u * pow(v, -1, p) % p

    slope = frac(*float.fromhex("0x1.74b49cf3902d4p-2").as_integer_ratio())
    b = (slope - frac(13, 120)) % p if web else 0
    rows = []
    while len(rows) < 600:
        x, y = random.randrange(p), random.randrange(p)
        a = (x - slope * y) % p
        c = (frac(2, 5) - frac(y, 6)) % p
        z = (frac(y, 25) + frac(a * (c - a), 5)) % p
        dx = frac(c - 2 * a, 5)
        dy = (frac(1, 25) - slope * dx - frac(a, 30)) % p
        g = (1 + dx * dx + dy * dy) % p
        root = pow(g, (p + 1) // 4, p)
        if not root or root**2 % p != g:
            continue
        h = frac(1, 2000 * root)
        rows.append([x, y, z, dx * h % p, dy * h % p, -h])
    raw = np.array(rows, dtype=np.int64)
    summary = {}
    for distance in (0, 1):
        x, y, z = ((raw[:, :3] + distance * raw[:, 3:]) % p).T
        if web:
            u, w = (b * x + y) % p, (x - b * y) % p
            inv = pow(1 + b * b, -1, p)
            xx, yy = (b * u + w) * inv % p, (u - b * w) * inv % p
        else:
            u, w = x, y
            xx, yy = u, w
        if not (np.array_equal(x, xx) and np.array_equal(y, yy)):
            raise ValueError("chart inverse")
        a = (xx - slope * yy) % p
        c = (frac(2, 5) - yy * frac(1, 6)) % p
        defect = (z - yy * frac(1, 25) - a * (c - a) * frac(1, 5)) % p
        if bool(np.any(defect)) != bool(distance):
            raise ValueError("negative control")
        factors = []
        for v in (u, z, w):
            powers = [np.ones_like(v)]
            for _ in range(18):
                powers.append(powers[-1] * v % p)
            factors.append(powers)
        A, B, C = factors
        M = np.column_stack([A[i] * B[j] * C[k] % p for i, j, k in POWERS])
        degree = rank(M, p)
        summary["offset" if distance else "middle"] = degree
    return {"prime": p, "web": web, **summary}


if __name__ == "__main__":
    tests = [image(p, web) for p in (65519, 8191) for web in (False, True)]
    print(json.dumps(tests, indent=2))
    raise SystemExit(not all(t["offset"] == 570 and t["middle"] < 570 for t in tests))
