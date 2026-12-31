"""Eliminate shared rib-to-web corrections before the connected web."""

import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np
from interior import Z
from layers import OUT, PARTS
from measure import rel
from scipy.linalg import solve_triangular
from scipy.linalg.lapack import dpotrf

N = Z.size
ORDER = [*range(17, 44), *range(17)]


def references(ribs):
    src = Path(os.environ["JET_AXIS" if ribs else "JET_MOMENT"])
    forces = []
    work = []
    for n in (16, 18):
        with np.load(src / f"inside{n}-{ribs}.npz") as data:
            forces.append(data["force"].ravel())
            work.append(float(data["work"]))
    return np.column_stack(forces), work


def block(row):
    with np.load(OUT / f"block{row}.npz") as data:
        return data["idx"], data["k"], int(data["count"])


def action(z, ribs, *, omit=False):
    result = np.zeros_like(z)
    size = count = 0
    for row, (m, _) in enumerate(PARTS):
        if bool(m.mid) != ribs:
            continue
        ids, k, points = block(row)
        if omit:
            k[:672, 672:] = 0
            k[672:, :672] = 0
        result[ids] += k @ z[ids]
        size += k.nbytes
        count += points
    return result, size, count


def compare(ribs):
    u = Z.ravel()
    f, work = references(ribs)
    v, size, count = action(u, ribs)
    report = {"bytes": size, "count": count}
    for j, n in enumerate((16, 18)):
        report[n] = {"load": rel(v, f[:, j]), "work": float(abs(u @ v / work[j] - 1))}
    if ribs:
        report["omitted"] = rel(action(u, ribs, omit=True)[0], f[:, 0])
    return report, f


def eliminate(rhs):
    # A local Schur update passes to the first later element touching its border.
    owner = np.full(N, -1)
    labels = []
    for i, row in enumerate(ORDER):
        with np.load(OUT / f"block{row}.npz") as src:
            idx = src["idx"]
        labels.append(idx)
        owner[idx] = i
    assert min(owner) >= 0
    incoming = [[] for _ in ORDER]
    factors = []
    history = []
    report = {"fronts": history}
    for i, row in enumerate(ORDER):
        idx, k, _ = block(row)
        matrices = [(idx, k), *incoming[i]]
        incoming[i] = []
        ids = np.unique(np.concatenate([names for names, _ in matrices]))
        rest = ids[owner[ids] == i]
        keep = ids[owner[ids] > i]
        perm = np.r_[rest, keep]
        assert len(perm) == len(ids) and len(rest) > 0
        loc = np.full(N, -1)
        loc[perm] = np.arange(len(ids))
        a = np.zeros((len(ids), len(ids)))
        for names, v in matrices:
            p = loc[names]
            a[np.ix_(p, p)] += v
        d = len(rest)
        c, info = dpotrf(a[:d, :d], lower=True)
        history.append({"row": row, "eliminated": d, "retained": len(keep)})
        assert info >= 0
        if info:
            report["failure"] = {"row": row, "info": info, "index": int(rest[info - 1])}
            return report, None
        b = solve_triangular(c, a[:d, d:], lower=True)
        rhs[rest] = solve_triangular(c, rhs[rest], lower=True)
        rhs[keep] -= b.T @ rhs[rest]
        if len(keep):
            following = next(
                j for j in range(i + 1, len(ORDER)) if np.intersect1d(keep, labels[j]).size
            )
            incoming[following].append((keep, a[d:, d:] - b.T @ b))
        factors.append((rest, keep, c, b))
    assert sum(len(x[0]) for x in factors) == N
    report["factor_bytes"] = sum(c.nbytes + b.nbytes for _, _, c, b in factors)
    for rest, keep, c, b in reversed(factors):
        rhs[rest] = solve_triangular(c.T, rhs[rest] - b @ rhs[keep])
    return report, rhs


def run():
    web, f = compare(False)
    ribs, g = compare(True)
    load = f + g
    start = perf_counter()
    report, x = eliminate(load.copy())
    report["solve_s"] = perf_counter() - start
    report.update(web=web, ribs=ribs)
    if x is not None:
        r = action(x, False)[0] + action(x, True)[0]
        for j, n in enumerate((16, 18)):
            report[n] = {"load": rel(r[:, j], load[:, j]), "displacement": rel(x[:, j], Z.ravel())}
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
