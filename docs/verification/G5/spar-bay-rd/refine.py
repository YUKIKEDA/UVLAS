"""Independent solid refinement with sequential elimination of complete chord strips."""

import json
import sys
from pathlib import Path

import numpy as np
import solid
from compare import difference, maximum
from scipy.linalg import cho_factor, cho_solve


def cells(nt, z, extra):
    t, s, r, w, d, _ = solid.tensor(4, z, extra)
    p, _ = solid.basis(4, extra)[:2]
    for row in range(nt):
        station = (p + row) / nt
        speed = solid.transforms(station)[1]
        yield (t + row) / nt, s, r, w / nt, d, speed.repeat(len(s) // len(p), axis=0)


def solve(n, z, extra=0):
    nt = n or 1
    law = solid.material()
    widths = np.array([4, 2, 1, 1, 1, 2, 2]) * n if n else np.ones(7, dtype=int)
    start = 4 * sum(widths[:3])
    end = start + 4 * widths[3]
    free = np.ones((4 * sum(widths) + 1, nt * 4 + 1, 8 * z + 1, 3), dtype=bool)
    free[:, 0] = False
    free[start : end + 1, :, 0] = False
    ids = np.full(free.shape, -1)
    total = int(free.sum())
    ids[free] = np.arange(total)
    saved = []
    local = []
    spans = list(cells(nt, z, extra))
    history = 0
    column = 0
    for j, count in enumerate(widths):
        for m in range(count):
            strip = ids[column : column + 5]
            base = strip[strip >= 0][0]
            size = int(np.sum(strip >= 0))
            block = np.zeros((size + 2, size + 2))
            head = np.count_nonzero(strip[0] >= 0)
            front = np.r_[0:head, size : size + 2]
            block[np.ix_(front, front)] += history
            for row, (t, s, r, w, grad, speed) in enumerate(spans):
                data = (t, (s + m) / count, r, w / count, grad * [nt, count, 1], speed)
                for layer in range(8):
                    k = solid.cell(data, j, layer, law)
                    ix = (
                        strip[:, 4 * row : 4 * row + 5, z * layer : z * layer + z + 1]
                        .transpose(1, 0, 2, 3)
                        .ravel()
                    )
                    keep = np.r_[ix >= 0, True, True]
                    loc = np.r_[ix[ix >= 0], total, total + 1]
                    sub = k[np.ix_(keep, keep)]
                    local.append((loc, sub))
                    where = np.r_[loc[:-2] - base, size, size + 1]
                    block[np.ix_(where, where)] += sub
            column += 4
            stop = size - (np.count_nonzero(strip[-1] >= 0) if column < len(ids) - 1 else 0)
            diag = block[:stop, :stop]
            cross = block[:stop, stop:]
            scale = np.sqrt(diag.diagonal())
            factor = cho_factor(diag / np.outer(scale, scale))
            response = -cho_solve(factor, cross / scale[:, None]) / scale[:, None]
            history = block[stop:, stop:] + cross.T @ response
            saved.append((base, response))
    x = np.zeros((total + 2, 2))
    x[-2:] = np.eye(2)
    for base, op in reversed(saved):
        a, b = op.shape
        x[base : base + a] = op[:, :-2] @ x[base + a : base + a + b - 2] + op[:, -2:]
    residual = np.zeros_like(x)
    load = np.zeros_like(x)
    for loc, k in local:
        residual[loc] += k @ x[loc]
        load[loc] += k[:, -2:]
    ratio = np.linalg.norm(residual[:-2], axis=0) / (
        1e-12 + 1e-7 * np.linalg.norm(load[:-2], axis=0)
    )
    end_t = np.ones(2)
    points = solid.wing(
        end_t, np.array([solid.grid(end_t)[-1][0], solid.grid(end_t)[0][1]]), np.full(2, 0.5)
    )
    tip = solid.motion(solid.transforms(end_t)[0], points)
    correction = x[ids[[-1, 0], -1, 4 * z]].transpose(0, 2, 1)
    row = {
        "n": n,
        "z": z,
        "extra": extra,
        "dofs": total,
        "residual": ratio.tolist(),
        "locked": np.diag(load[-2:]).tolist(),
        "stiffness": np.diag(x.T @ residual).tolist(),
        "tip": (tip + correction).transpose(1, 0, 2).reshape(2, 6).tolist(),
    }
    print(row, file=sys.stderr, flush=True)
    return row


def check():

    old = json.loads(Path("../spar-reference-rd/solid.json").read_text())["rows"][1]
    rows = [solve(n, 1) for n in (0, 1, 2, 4)] + [solve(2, 2), solve(4, 1, 1)]
    verify = difference(old, rows[0])
    area = difference(rows[2], rows[3])
    depth = difference(rows[2], rows[4])
    quad = difference(rows[3], rows[5])
    valid = (
        max(max(row["residual"]) for row in rows) <= 1
        and maximum(verify) <= 1e-5
        and maximum(quad) <= 1e-4
    )
    return {
        "rows": rows,
        "previous": verify,
        "area": area,
        "depth": depth,
        "quadrature": quad,
        "verified": valid,
        "converged": valid and max(maximum(area), maximum(depth)) <= 0.01,
    }


if __name__ == "__main__":
    result = check()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["converged"])
