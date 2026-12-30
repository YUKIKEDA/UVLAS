"""Hierarchical span enrichment and sparse block assembly for the v2 diagnosis."""

import json
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np
from geometry import tr
from mechanics import LAW
from numpy.polynomial.legendre import legder, leggauss, legval
from scipy.linalg import cho_solve_banded, cholesky_banded
from scipy.sparse import bsr_matrix
from variational import DEG, SIZE, coefficients, extend, region, tip, transverse
from width import packed


def functions(t):
    result = [(1 - t, -1)]
    for i in range(3):
        poly = np.eye(3)[i]
        u = legval(2 * t - 1, poly)
        du = 2 * legval(2 * t - 1, legder(poly))
        result.append((4 * t * (1 - t) * u, (4 - 8 * t) * u + 4 * t * (1 - t) * du))
    return [*result, (t, 1)]


def local(g, side, nz):
    v, dt, dw = transverse(g, side)
    depth = np.r_[1, 2, np.tile([0, 1, 2], DEG if side else 0)]
    base, slope = extend(g)
    shape = functions(g.t[:, None])
    count = 3 * len(depth) * len(shape) + 2
    block = np.zeros((count, count))
    points, weights = leggauss(nz)
    for j, angle in enumerate(np.deg2rad([0, 45, -45, 90, 90, -45, 45, 0])):
        c, s = np.cos(angle), np.sin(angle)
        frame = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for z, weight in zip(points, weights, strict=True):
            r = (j + (z + 1) / 2) / 8
            d = r * 0.001
            jac = np.stack([g.pt + d * g.nt, g.pw + d * g.nw, g.n], axis=2)
            volume = g.area * weight * 0.0000625 * np.linalg.det(jac)
            if np.min(volume) <= 0:
                raise ValueError("volume")
            pull = np.linalg.inv(jac) @ frame
            triplets = [
                np.stack(
                    (
                        (h * dt + dh * v) * r**depth,
                        h * dw * r**depth,
                        h * v * 1000 * depth * r ** (depth - 1),
                    ),
                    axis=2,
                )
                for h, dh in shape
            ]
            grad = np.concatenate(triplets, axis=1) @ pull
            modes = packed(frame[:, None, :, :, None] * grad[:, :, None, None, :]).reshape(
                len(volume), count - 2, 6
            )
            beam = np.concatenate([(base + d * slope)[:, :, :, 1:], slope[:, :, :, :1]], axis=3)
            prescribed = packed(tr(frame)[:, None] @ beam @ pull[:, None])
            op = np.concatenate([modes, prescribed], axis=1) * np.sqrt(volume)[:, None, None]
            block += (
                op.transpose(1, 0, 2).reshape(count, -1)
                @ (op @ LAW).transpose(1, 0, 2).reshape(count, -1).T
            )
    return (block + block.T) / 2


def assemble(order):
    blocks = [{} for _ in range(64)]
    rhs = np.zeros((64 * SIZE, 2))
    elastic = np.zeros((2, 2))
    for row in range(16):
        for side in (-1, 0, 1):
            g = region(row, side, order)
            k = local(g, side, order[2])
            ids = coefficients(side)
            elastic += k[-2:, -2:]
            for i in range(5):
                j = 4 * row - 1 + i
                if j < 0:
                    continue
                section = k[i * len(ids) : (i + 1) * len(ids)]
                rhs[j * SIZE + ids] += section[:, -2:]
                for u in range(5):
                    other = 4 * row - 1 + u
                    if other < 0:
                        continue
                    if other not in blocks[j]:
                        blocks[j][other] = np.zeros((SIZE, SIZE))
                    blocks[j][other][np.ix_(ids, ids)] += section[
                        :, u * len(ids) : (u + 1) * len(ids)
                    ]
    data = np.array([k for group in blocks for k in group.values()])
    indices = np.array([j for group in blocks for j in group])
    ptr = np.cumsum([0, *map(len, blocks)])
    return bsr_matrix((data, indices, ptr), shape=(64 * SIZE, 64 * SIZE)).tocsr(), rhs, elastic


def solve(system, degree, p):
    full, forcing, k = system
    slots = np.r_[0 : 6 + 9 * p, 6 + 9 * DEG : 6 + 9 * DEG + 9 * p]
    ids = np.concatenate([j * SIZE + slots for j in range(64) if j % 4 < degree - 1 or j % 4 == 3])
    a = full[ids, :][:, ids]
    load = forcing[ids]
    scale = np.sqrt(a.diagonal())
    index = a.tocoo()
    keep = index.row >= index.col
    i, j = index.row[keep], index.col[keep]
    band = np.zeros((1 + max(i - j), len(ids)))
    band[i - j, j] = index.data[keep] / (scale[i] * scale[j])
    factor = cholesky_banded(band, lower=True)

    def run(b):
        rhs = -load - a @ b
        x = cho_solve_banded((factor, True), rhs / scale[:, None]) / scale[:, None]
        residual = np.max(
            np.linalg.norm(a @ x - rhs, axis=0) / (1e-12 + 1e-7 * np.linalg.norm(rhs, axis=0))
        )
        return x + b, residual

    def stiffness(x):
        return np.diag(k + 2 * load.T @ x + x.T @ (a @ x))

    shift = np.zeros_like(load)
    shift[-len(slots) + 2] = 0.0001
    x, r = run(0 * shift)
    y, s = run(shift)
    observe = tip()
    displacement = observe[:, -2:] + observe[:, -SIZE - 2 : -2][:, slots] @ x[-len(slots) :]
    return {
        "p": p,
        "degree": degree,
        "dofs": len(ids),
        "stiffness": stiffness(x).tolist(),
        "tip": displacement.T.tolist(),
        "residual": max(r, s),
        "lift": error(stiffness(x), stiffness(y)),
        "field": error(x, y),
        "negative": error(stiffness(shift), stiffness(0 * shift)),
    }


def error(x, y):
    x, y = np.asarray(x), np.asarray(y)
    return float(np.max(abs(x - y)) / (1e-10 + 1e-5 * np.max(abs(x))))


def experiment(prior):
    def sample(order):
        system = assemble(order)
        return [solve(system, d, p) for d in (2, 3, 4) for p in (4, 6)]

    low = sample((6, 10, 2))
    high = sample((10, 14, 3))
    baseline = max(
        error(r[key], s[key])
        for seq, name in [(low, "low"), (high, "high")]
        for r, s in zip(seq[:2], prior[name][-2:], strict=True)
        for key in ("stiffness", "tip")
    )
    quad = max(error(a["stiffness"], b["stiffness"]) for a, b in zip(low, high, strict=True))
    ok = baseline <= 1 and quad <= 1
    for seq in (low, high):
        ok = ok and all(max(r["field"], r["lift"], r["residual"]) <= 1 < r["negative"] for r in seq)
        for group in (seq[::2], seq[1::2], seq[0:2], seq[2:4], seq[4:6]):
            for a, b in pairwise(group):
                x, y = np.array(a["stiffness"]), np.array(b["stiffness"])
                ok = ok and np.all(y > 0) and np.all(y - x <= 1e-10 + 1e-5 * x)
    changes = []
    for i in (-2, -3):
        end = np.array(high[-1]["tip"])
        delta = np.linalg.norm(high[i]["tip"] - end, axis=1) / np.linalg.norm(end, axis=1)
        changes.append(
            {
                "tip": delta.tolist(),
                "stiffness": abs(
                    np.array(high[i]["stiffness"]) / high[-1]["stiffness"] - 1
                ).tolist(),
            }
        )
    stable = max(max(c[key]) for c in changes for key in ("tip", "stiffness")) <= 0.05
    return {
        "low": low,
        "high": high,
        "changes": changes,
        "baseline": baseline,
        "integration": quad,
        "verified": bool(ok),
        "converged": bool(ok and stable),
    }


if __name__ == "__main__":
    result = experiment(json.loads(Path(sys.argv[1]).read_bytes()))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["converged"])
