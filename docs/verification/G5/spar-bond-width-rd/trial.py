"""Vary only the chord dependence above the physical four-millimetre bond."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from compare import difference, maximum
from elastic import add, energy, moments
from jets import SIZE, grids, joined, kernel
from numpy.polynomial.legendre import Legendre
from scipy.linalg import solve_triangular
from solve import solve, tip
from span import functions

BASE = 475
MASK = 3 * SIZE + 1
HASH = "31873ae86437ef95bf64124c17dc5637b55a60ca5d976bd5ffb54c279909a9ca"


def enrich(t, w, side):
    u = np.full_like(w, side) if side else w / 0.002
    data = np.zeros((len(t), 3, 3, 48))
    for m in range(6):
        p = Legendre.basis(m + 1)
        a = p(u)
        b = p.deriv()(u) * 500 if not side else 0
        for j, (f, df) in enumerate(functions(t)[1:]):
            for k in (1, 2):
                idx = 8 * m + j * 2 + k - 1
                data[:, :, k, idx] = np.column_stack([f * a, df * a, f * b])
    return data


def verify_trace():
    t = np.linspace(0, 1, 17)
    edge = root = trace = 0.0
    for side in (-1, 1):
        w = np.full_like(t, 0.002 * side)
        a = enrich(t, w, side)
        b = enrich(t, w, 0)
        edge = max(edge, float(np.max(abs(a[:, 0] - b[:, 0]))))
        root = max(root, float(np.max(abs(a[0, 0]))), float(np.max(abs(b[0, 0]))))
    for w in np.linspace(-0.002, 0.002, 11):
        trial = enrich(t, np.full_like(t, w), 0)
        trace = max(trace, float(np.max(abs(trial[:, 0, 0]))))
        root = max(root, float(np.max(abs(trial[0, 0]))))
    return {"bond": trace, "root": root, "edge": edge}


def fields(g, side, cell, table):
    slots, jets = joined(g, side, cell, table)
    augmented = enrich(g.t, g.w, side)
    more = np.concatenate([augmented[:, 1], augmented[:, 2], augmented[:, 0, 1:]], axis=1)
    idx = np.r_[slots, np.arange(BASE + 1, BASE + 49)]
    return idx, np.concatenate([jets, more], axis=-1)


def condition(table):
    arrays = []
    for cell, side, g in grids(6):
        ids, values = fields(g, side, cell, table)
        modes = np.zeros((*values.shape[:2], BASE + 49))
        modes[:, :, ids] = values
        modes *= np.array([12, 12, 12, 1, 1, 1, 1000, 1000])[None, :, None]
        arrays.append(modes.reshape(-1, BASE + 49))
    keep = np.delete(np.arange(BASE + 49), MASK)
    a = np.vstack(arrays)[:, keep]
    scale = np.linalg.norm(a, axis=0)
    r = np.linalg.qr(a / scale, mode="r")
    coefficients = np.zeros((BASE + 49, len(keep)))
    coefficients[keep] = solve_triangular(r, np.eye(len(keep))) / scale[:, None]
    return coefficients, float(np.linalg.cond(r))


def observation(table, basis):
    prev, baseline = tip(table)
    new = []
    for side in (1, -1):
        values = enrich(np.ones(1), np.zeros(1), side)
        new.append([1, 0.5, 0.25] @ values[0, 0])
    return np.column_stack((prev, new)) @ basis, baseline


def evaluate(table, basis, n, nz):
    total = 3 * basis.shape[1]
    k = np.zeros((total + 2, total + 2))
    blocks = []
    for i, (cell, side, g) in enumerate(grids(n)):
        slots, v = fields(g, side, cell, table)
        h = moments(g, nz)
        blocks.append(h)
        add(k, h, v @ basis[slots])
        if i % 12 == 11:
            print(n, i + 1, file=sys.stderr, flush=True)
    target, lift = observation(table, basis)
    rows = []
    xs = []
    for m in (0, 1, 6):
        size = BASE + 8 * m
        keep = np.r_[0 : 3 * size, total, total + 1]
        matrix = k[np.ix_(keep, keep)]
        x, row = solve((matrix + matrix.T) / 2, (target[:, :size], lift))
        xs.append(x)
        rows.append({**row, "degree": m})
    physical = np.zeros((3, 2))
    for (cell, side, g), block in zip(grids(n), blocks, strict=True):
        slots, v = fields(g, side, cell, table)
        mapped = v @ basis[slots]
        for j, x in enumerate(xs):
            physical[j] += energy(block, mapped[:, :, : len(x) // 3], x)
    for row, value in zip(rows, physical, strict=True):
        row["reintegrated"] = value.tolist()
    return rows


def run(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("PG conversion differs")
    n, table = kernel(path)
    if n != 324:
        raise ValueError("PG kernel")
    trace = verify_trace()
    basis, condition_number = condition(table)
    low = evaluate(table, basis, 12, 3)
    high = evaluate(table, basis, 16, 4)
    source = Path("../spar-bay-rd")
    prior = json.loads((source / "result.json").read_text())["fine"][1]
    reference = json.loads((source / "reference.json").read_text())
    same = difference(prior, high[0])
    quad = [difference(a, b) for a, b in zip(low, high, strict=True)]
    delta = [difference(row, reference["rows"][-1]) for row in high]
    verified = all(
        max(row["residual"]) <= 1
        and row["min_scaled"] > 0
        and np.max(abs(np.array(row["reintegrated"]) / row["stiffness"] - 1)) <= 1e-4
        for row in low + high
    )
    verified = (
        verified and max(maximum(r) for r in [same, *quad]) <= 1e-4 and max(trace.values()) <= 1e-12
    )
    for group in (low, high):
        k = np.array([row["stiffness"] for row in group])
        verified = verified and np.all(k[1:] <= 1.0001 * k[:-1])
    return {
        "coarse": low,
        "fine": high,
        "previous": same,
        "quadrature": quad,
        "trace": trace,
        "condition": condition_number,
        "difference": delta,
        "verified": bool(verified),
        "matched": bool(reference["converged"] and verified and maximum(delta[-1]) <= 0.05),
    }


if __name__ == "__main__":
    result = run(Path(sys.argv[1]))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["matched"])
