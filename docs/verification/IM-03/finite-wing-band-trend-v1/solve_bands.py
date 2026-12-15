"""Solve the even half of each steady plane and verify both halves from the original rows."""

import argparse
import json
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "finite-wing-steady-bands-v1"
DIGEST = {
    "horseshoes.py": "53a51b10be2c6fb326011a3bbd330cf4604a797fbe70a16048dc3398b92fa5ca",
    "rings.py": "b9d5c7c6969beec6cd3c09b857623af657febda2108906b3a28012e0c8931ea1",
    "horseshoes.json": "e84881f28bb78bb35c52e8af02b7dce0284b77ad7b95a9aa541aee6f6a27986d",
}
for name, stamp in DIGEST.items():
    if sha256((PRIOR / name).read_bytes()).hexdigest() != stamp:
        raise ValueError("Unrecognized reference inputs")
sys.path.insert(0, str(PRIOR))
import horseshoes as h  # noqa: E402


def unit_kernel(lattice, ids):
    left, right, p, normal = lattice

    def directions(start):
        r = p[ids, None, :] - start
        size = np.linalg.norm(r, axis=2)
        unit = r / size[:, :, None]
        factor = (1 + unit[:, :, 0]) / (r[:, :, 1] ** 2 + r[:, :, 2] ** 2)
        return (
            unit,
            1 / size,
            (r[:, :, 1] * normal[ids, None, 2] - r[:, :, 2] * normal[ids, None, 1]) * factor,
        )

    u, x, left_leg = directions(left)
    v, y, right_leg = directions(right)
    denom = np.sum((u + v) ** 2, axis=2)
    bound = 2 * (x + y) * np.sum(np.cross(u, v) * normal[ids, None, :], axis=2) / denom
    return (bound + right_leg - left_leg) / (4 * np.pi)


def original(lattice, ids):
    left, right, p, normal = lattice
    a, b = p[ids, None, :] - left, p[ids, None, :] - right
    ra, rb = np.linalg.norm(a, axis=2), np.linalg.norm(b, axis=2)
    v = h.span(a, b, ra, rb, 0.0)
    for axis, (u, w) in enumerate(zip(h.leg(a, ra, 0.0), h.leg(b, rb, 0.0), strict=True), 1):
        v[:, :, axis] += w - u
    return np.sum(v * normal[ids, None, :], axis=2) / (4 * np.pi)


def solve(lattice, n):
    size = len(lattice[0])
    right = np.arange(size).reshape(-1, n)[:, n // 2 :].ravel()
    left = np.arange(size).reshape(-1, n)[:, n // 2 - 1 :: -1].ravel()
    matrix = np.empty((size // 2, size // 2))
    for k in range(0, size // 2, 16):
        rows = slice(k, k + 16)
        coefficients = unit_kernel(lattice, right[rows])
        matrix[rows] = coefficients[:, right] + coefficients[:, left]
    rhs = -20 * lattice[3][:, 2]
    half = np.linalg.solve(matrix, rhs[right])
    x = np.empty(size)
    x[right] = x[left] = half
    return x, rhs


def verify(lattice, x, rhs, small):
    residual = np.empty_like(rhs)
    maximum = 0.0
    for k in range(0, len(x), 16):
        rows = slice(k, k + 16)
        full = original(lattice, rows)
        residual[rows] = full @ x - rhs[rows]
        if small:
            other = unit_kernel(lattice, rows)
            error = np.max(np.abs(full - other) / (1 + np.abs(full)))
            if not error < 1e-9:
                raise ValueError("Different uncompressed coefficients")
            maximum = max(maximum, float(error))
    norm = float(np.linalg.norm(residual) / np.linalg.norm(rhs))
    if not norm < 1e-11:
        raise ValueError("Full residual too large")
    return norm, maximum if small else None


def run(d, n):
    lattice = h.grid(16, n, d)
    x, rhs = solve(lattice, n)
    norm, difference = verify(lattice, x, rhs, n < 768)
    f, my, bands = h.loads(*lattice[:2], x)
    record = h.rings.observe({"F": [0, 0, f], "M": [0, my, 0], "bands": bands, "residual": norm})
    if n < 768:
        reference = json.loads((PRIOR / "horseshoes.json").read_bytes())[h.rings.case(16, n, d)][
            "ideal"
        ]
        for key in ("Fz", "My", "bands"):
            if not np.max(np.abs(np.asarray(record[key]) / reference[key] - 1)) < 1e-10:
                raise ValueError("Different original observation")
    record.update(
        dihedral=d,
        span=n,
        coefficient_difference=difference,
        boundaries=[*lattice[0][:n, 1], lattice[1][n - 1, 1]],
        density=(24 * x.reshape(16, n).sum(axis=0)).tolist(),
    )
    return record


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("dihedral", type=int, choices=(0, 5))
    cli.add_argument("span", type=int, choices=(96, 192, 384, 768))
    args = cli.parse_args()
    print(json.dumps(run(args.dihedral, args.span), indent=2, sort_keys=True, allow_nan=False))
