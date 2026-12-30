"""Fixed-dimension scalar conditioning and full vector Ritz assembly."""

import json
import sys
from pathlib import Path

import numpy as np
from compare import difference, maximum
from elastic import add, energy, moments
from geometry import initialize
from jets import SIZE, extra, grids, joined, kernel, pg
from motion import prepare
from scipy.linalg import cho_factor, cho_solve, solve_triangular
from variational import bound, extend


def condition(table):
    arrays = []
    count = 4 * SIZE + 324
    for cell, side, g in grids(6):
        idx, values = joined(g, side, cell, table)
        shape = np.zeros((*values.shape[:2], count))
        shape[:, :, idx] = values
        shape *= np.array([12, 12, 12, 1, 1, 1, 1000, 1000])[None, :, None]
        arrays.append(shape.reshape(-1, count))
    all_jets = np.vstack(arrays)

    def basis(ids):
        a = all_jets[:, ids]
        scale = np.linalg.norm(a, axis=0)
        h = a / scale
        r = np.linalg.qr(h, mode="r")
        s = np.linalg.svd(r, compute_uv=False)
        print("conditioning", s[0] / s[-1], file=sys.stderr, flush=True)
        x = solve_triangular(r, np.eye(len(ids))) / scale[:, None]
        result = np.zeros((count, len(ids)))
        result[ids] = x
        return result, float(s[0] / s[-1])

    return [basis(np.arange(4 * SIZE)), basis(np.delete(np.arange(count), 3 * SIZE + 1))]


def tip(table):
    out = np.zeros((2, 4 * SIZE + 324))
    prescribed = []
    for i, side in enumerate((1, -1)):
        g = prepare(initialize(np.array([0]), np.ones(1), bound(np.array([0.075]), side)[0]))
        a, x = extra(g, side)
        cell = (0, 0, 3) if i == 0 else (3, 3, 3)
        b, y = pg(g, cell, table[cell])
        out[i, np.r_[a, b + 4 * SIZE]] = [1, 0.5, 0.25] @ np.concatenate([x, y], axis=-1)[0, 0]
        base, slope = extend(g)
        prescribed.append(base[0, :, :, 0] + 0.0005 * slope[0, :, :, 0])
    return out, np.hstack(prescribed)


def solve(matrix, observe):
    k = matrix[:-2, :-2]
    load = matrix[:-2, -2:]
    scale = np.sqrt(k.diagonal())
    normalized = k / np.outer(scale, scale)
    eig = np.linalg.eigvalsh(normalized)
    print("minimum eigenvalue", eig[0], file=sys.stderr, flush=True)
    factor = cho_factor(normalized)
    x = -cho_solve(factor, load / scale[:, None]) / scale[:, None]
    residual = k @ x + load
    ratio = np.linalg.norm(residual, axis=0) / (1e-12 + 1e-7 * np.linalg.norm(load, axis=0))
    stiff = matrix[-2:, -2:] + load.T @ x + x.T @ residual
    position, lift = observe
    tip_value = lift + np.kron(position, np.eye(3)).dot(x).T
    return x, {
        "dofs": len(x),
        "residual": ratio.tolist(),
        "stiffness": np.diag(stiff).tolist(),
        "tip": tip_value.tolist(),
        "locked": np.diag(matrix[-2:, -2:]).tolist(),
        "min_scaled": float(eig[0]),
        "condition": float(eig[-1] / eig[0]),
    }


def integrate(table, bases, n, nz):
    matrices = [np.zeros((3 * b.shape[1] + 2,) * 2) for b, _ in bases]
    blocks = []
    for index, (cell, side, g) in enumerate(grids(n)):
        slots, v = joined(g, side, cell, table)
        h = moments(g, nz)
        blocks.append(h)
        for matrix, (b, _) in zip(matrices, bases, strict=True):
            add(matrix, h, v @ b[slots])
        if index % 12 == 11:
            print("cells", n, index + 1, file=sys.stderr, flush=True)
    observation, baseline = tip(table)
    rows = []
    for matrix, (basis, condition_number) in zip(matrices, bases, strict=True):
        x, row = solve((matrix + matrix.T) / 2, (observation @ basis, baseline))
        row["jet_condition"] = condition_number
        physical = np.zeros(2)
        for (cell, side, g), block in zip(grids(n), blocks, strict=True):
            slots, v = joined(g, side, cell, table)
            physical += energy(block, v @ basis[slots], x)
        row["reintegrated"] = physical.tolist()
        rows.append(row)
    return rows


def run(path):
    n, table = kernel(path)
    if n != 324:
        raise ValueError("missing PG fields")
    bases = condition(table)
    coarse = integrate(table, bases, 12, 3)
    fine = integrate(table, bases, 16, 4)
    previous = json.loads(Path("../spar-reference-rd/candidate.json").read_text())["fine"]
    reference = json.loads(Path("reference.json").read_text())
    same = difference(previous, fine[0])
    quadrature = [difference(a, b) for a, b in zip(coarse, fine, strict=True)]
    delta = [difference(row, reference["rows"][-1]) for row in fine]
    rows = coarse + fine
    verified = all(
        max(r["residual"]) <= 1
        and r["min_scaled"] > 0
        and np.max(abs(np.array(r["reintegrated"]) / r["stiffness"] - 1)) <= 1e-4
        for r in rows
    )
    verified = (
        verified
        and max(maximum(r) for r in [same, *quadrature]) <= 1e-4
        and all(
            np.all(np.array(case[1]["stiffness"]) <= 1.0001 * np.array(case[0]["stiffness"]))
            for case in (coarse, fine)
        )
    )
    return {
        "coarse": coarse,
        "fine": fine,
        "previous": same,
        "quadrature": quadrature,
        "difference": delta,
        "verified": bool(verified),
        "matched": bool(reference["converged"] and verified and maximum(delta[1]) <= 0.05),
    }


if __name__ == "__main__":
    result = run(sys.argv[1])
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["matched"])
