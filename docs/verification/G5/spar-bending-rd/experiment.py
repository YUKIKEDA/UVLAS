"""Cross the bond, thickness and mesh restrictions on the independent solid bay."""

import json
import sys

import numpy as np
import solid
from refine import cells
from scipy.linalg import cho_factor, cho_solve


def through(layer, layerwise):
    if layerwise:
        return np.eye(3)
    depth = (layer + np.array([0, 0.5, 1])) / 8
    return np.stack(
        [(1 - depth) * (1 - 2 * depth), 4 * depth * (1 - depth), depth * (2 * depth - 1)], axis=1
    )


def restrict(k, layer, layerwise, tied):
    width = np.ones((5, 1)) if tied else np.eye(5)
    vertical = through(layer, layerwise)
    if layerwise and not tied:
        return k
    transform = np.kron(np.kron(np.eye(5), width), np.kron(vertical, np.eye(3)))
    extended = np.zeros((len(k), transform.shape[1] + 2))
    extended[:-2, :-2] = transform
    extended[-2:, -2:] = np.eye(2)
    return extended.T @ k @ extended


def layout(n, layerwise, tied):
    counts = np.array([4, 2, 1, 1, 1, 2, 2]) * n
    columns = 4 * counts
    if tied:
        columns[3] = 0
    nz = 17 if layerwise else 3
    fixed = np.zeros((1 + sum(columns), 4 * n + 1, nz, 3), dtype=bool)
    fixed[:, 0] = True
    start = sum(columns[:3])
    fixed[start : start + columns[3] + 1, :, 0] = True
    ids = np.full(fixed.shape, -1)
    ids[~fixed] = np.arange(np.count_nonzero(~fixed))
    return ids, counts


def solve(n, layerwise, allow):
    law = solid.material()
    spans = list(cells(n, 2, 0))
    ids, counts = layout(n, layerwise, not allow)
    total = int(ids.max() + 1)
    records = []
    ops = []
    carry = 0
    col = 0
    for j, count in enumerate(counts):
        tied = j == 3 and not allow
        width = 1 if tied else 5
        for m in range(count):
            strip = ids[col : col + width]
            free = strip[strip >= 0]
            first = free[0]
            size = len(free)
            block = np.zeros((size + 2, size + 2))
            left = np.count_nonzero(strip[0] >= 0)
            front = np.r_[0:left, size : size + 2]
            block[np.ix_(front, front)] += carry
            for i, (t, s, r, w, grad, speed) in enumerate(spans):
                data = (t, (s + m) / count, r, w / count, grad * [n, count, 1], speed)
                for layer in range(8):
                    matrix = restrict(solid.cell(data, j, layer, law), layer, layerwise, tied)
                    z = 2 * layer if layerwise else 0
                    local = strip[:, 4 * i : 4 * i + 5, z : z + 3].transpose(1, 0, 2, 3).ravel()
                    mask = np.r_[local >= 0, True, True]
                    dofs = local[local >= 0]
                    idx = np.r_[dofs - first, size, size + 1]
                    sub = matrix[np.ix_(mask, mask)]
                    records.append((np.r_[dofs, total, total + 1], sub))
                    block[np.ix_(idx, idx)] += sub
            col += width - 1
            if tied:
                carry = block
                continue
            stop = size if col == len(ids) - 1 else size - np.count_nonzero(strip[-1] >= 0)
            a = block[:stop, :stop]
            b = block[:stop, stop:]
            d = np.sqrt(a.diagonal())
            factor = cho_factor(a / np.outer(d, d))
            op = -cho_solve(factor, b / d[:, None]) / d[:, None]
            ops.append((first, op))
            carry = block[stop:, stop:] + b.T @ op
    x = np.zeros((total + 2, 2))
    x[-2:] = np.eye(2)
    for offset, op in reversed(ops):
        r, c = op.shape
        x[offset : offset + r] = op[:, :-2] @ x[offset + r : offset + r + c - 2] + op[:, -2:]
    residual = np.zeros_like(x)
    rhs = np.zeros_like(x)
    for targets, sub in records:
        residual[targets] += sub @ x[targets]
        rhs[targets] += sub[:, -2:]
    ratios = np.linalg.norm(residual[:-2], axis=0) / (
        1e-12 + 1e-7 * np.linalg.norm(rhs[:-2], axis=0)
    )
    t = np.ones(2)
    w = np.array([solid.grid(t)[-1][0], solid.grid(t)[0][1]])
    lifted = solid.motion(solid.transforms(t)[0], solid.wing(t, w, np.full(2, 0.5)))
    tip = lifted + x[ids[[-1, 0], -1, 8 if layerwise else 1]].transpose(0, 2, 1)
    return {
        "bond_free_above": allow,
        "layerwise": layerwise,
        "scale": n,
        "dofs": total,
        "residual": ratios.tolist(),
        "stiffness": np.diag(x.T @ residual).tolist(),
        "locked": np.diag(rhs[-2:]).tolist(),
        "tip": tip.transpose(1, 0, 2).reshape(2, 6).tolist(),
    }


if __name__ == "__main__":
    scale = int(sys.argv[1])
    runs = []
    for layers in (False, True):
        for free in (False, True):
            row = solve(scale, layers, free)
            print(row, file=sys.stderr, flush=True)
            runs.append(row)
    print(json.dumps(runs, indent=2, allow_nan=False))
