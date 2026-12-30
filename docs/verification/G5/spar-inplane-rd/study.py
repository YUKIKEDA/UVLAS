"""Compare the four nested trial spaces on identical integration domains."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from compare import difference, maximum
from elastic import add, energy, moments
from geometry import initialize
from jets import kernel
from motion import prepare
from scipy.linalg import solve_triangular
from solve import solve, tip
from split import COUNT, fields, grids, scalar
from trial import HASH
from variational import bound

NAMES = ("unsplit", "chord", "span", "both")
PAIRS = ((0, 1), (2, 3), (0, 2), (1, 3))


def condition(table):
    a = np.zeros((87, 36, 8, COUNT))
    for j, (cell, side, g) in enumerate(grids(6)):
        ids, v = fields(g, side, cell, table)
        a[j][:, :, ids] = v
    a *= np.array([12, 12, 12, 1, 1, 1, 1000, 1000])[None, None, :, None]
    a = a.reshape(-1, COUNT)
    scale = np.linalg.norm(a, axis=0)
    a /= scale
    r = np.linalg.qr(a, mode="r")
    basis = solve_triangular(r, np.eye(COUNT)) / scale[:, None]
    sub = np.linalg.qr(r[:915, np.r_[0:523, 715:915]], mode="reduced")[0]
    return basis, sub, float(np.linalg.cond(r))


def observation(table):
    rows = np.zeros((2, COUNT))
    for j, side in enumerate((1, -1)):
        g = prepare(initialize(np.array([0]), np.ones(1), bound(np.array([0.075]), side)[0]))
        cell = (0, 0, 3) if side > 0 else (3, 3, 3)
        ids, v = scalar(g, side, cell, table)
        rows[j, ids] = [1, 0.5, 0.25] @ v[0, 0]
    return rows, tip(table)[1]


def reduced(k, target, lift, basis, sub):
    coeffs = []
    rows = []
    for name, size in zip(NAMES, (523, 715, 915, COUNT), strict=True):
        keep = np.r_[0 : 3 * size, 3 * COUNT : 3 * COUNT + 2]
        matrix = k[np.ix_(keep, keep)]
        b = basis[:, :size]
        if name == "span":
            q = np.zeros((3 * size + 2, 3 * sub.shape[1] + 2))
            q[:-2, :-2] = np.kron(sub, np.eye(3))
            q[-2:, -2:] = np.eye(2)
            matrix = q.T @ matrix @ q
            b = b @ sub
        x, row = solve((matrix + matrix.T) / 2, (target @ b, lift))
        rows.append({**row, "split": name})
        coeffs.append(b @ x.reshape(-1, 6))
    return rows, coeffs


def evaluate(table, basis, sub, n, nz):
    k = np.zeros((3 * COUNT + 2,) * 2)
    blocks = []
    for j, (cell, side, g) in enumerate(grids(n)):
        ids, v = fields(g, side, cell, table)
        h = moments(g, nz)
        blocks.append(h)
        add(k, h, v @ basis[ids])
        if j % 10 == 0:
            print(n, j + 1, file=sys.stderr, flush=True)
    rows, coeffs = reduced(k, *observation(table), basis, sub)
    physical = np.zeros((4, 2))
    for (cell, side, g), block in zip(grids(n), blocks, strict=True):
        ids, v = fields(g, side, cell, table)
        for j, x in enumerate(coeffs):
            physical[j] += energy(block, v, x[ids])
    for row, value in zip(rows, physical, strict=True):
        row["reintegrated"] = value.tolist()
    return rows


def run(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("PG conversion differs")
    n, table = kernel(path)
    if n != 324:
        raise ValueError("PG kernel")
    basis, sub, condition_number = condition(table)
    print("condition", condition_number, file=sys.stderr, flush=True)
    low = evaluate(table, basis, sub, 12, 3)
    high = evaluate(table, basis, sub, 16, 4)
    prior = json.loads(Path("../spar-bond-width-rd/result.json").read_text())["fine"][-1]
    reference = json.loads(Path("../spar-bay-rd/reference.json").read_text())
    same = difference(prior, high[0])
    quad = [difference(a, b) for a, b in zip(low, high, strict=True)]
    delta = [difference(row, reference["rows"][-1]) for row in high]
    verified = all(
        max(row["residual"]) <= 1
        and row["min_scaled"] > 0
        and np.max(abs(np.array(row["reintegrated"]) / row["stiffness"] - 1)) <= 1e-4
        for row in low + high
    )
    verified = verified and max(maximum(r) for r in [same, *quad]) <= 1e-4
    for group in (low, high):
        k = np.array([row["stiffness"] for row in group])
        verified = verified and all(np.all(k[j] <= 1.0001 * k[i]) for i, j in PAIRS)
    return {
        "coarse": low,
        "fine": high,
        "previous": same,
        "quadrature": quad,
        "condition": condition_number,
        "difference": delta,
        "effects": {NAMES[i] + "_to_" + NAMES[j]: difference(high[j], high[i]) for i, j in PAIRS},
        "verified": bool(verified),
        "matched": bool(reference["converged"] and verified and maximum(delta[-1]) <= 0.05),
    }


if __name__ == "__main__":
    result = run(Path(sys.argv[1]))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["matched"])
