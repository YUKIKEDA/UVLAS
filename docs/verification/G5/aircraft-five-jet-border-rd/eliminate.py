"""Condense the strip interior and its tip border toward the root."""

import json
from time import perf_counter

import numpy as np
from connected import SHARED, action, beams, inputs, read
from measure import rel
from scipy.linalg import solve_triangular
from scipy.linalg.lapack import dpotrf
from wing_blocks import OUT, layout


def factor(a):
    fac, info = dpotrf(a, lower=True, overwrite_a=True, clean=False)
    assert info >= 0
    return fac, info


def condense(row, prev, carry, beam, rhs):
    ids = layout(row)[1]
    keep = np.intersect1d(ids, layout(row - 1)[1]) if row else SHARED
    rest = np.setdiff1d(ids, keep)
    if prev is not None:
        tip = np.intersect1d(rest, prev)
        assert len(tip) == 297
        rest = np.r_[np.setdiff1d(rest, tip), tip]
    order = np.r_[rest, keep]
    lookup = np.full(61623, -1)
    lookup[ids] = np.arange(len(ids))
    x = lookup[rest]
    y = lookup[keep]
    a = read(row)
    d = a[np.ix_(x, x)].T
    c = a[np.ix_(y, x)].T
    h = a[np.ix_(y, y)]
    del a
    beam_tip = np.flatnonzero(rest < 96)
    assert np.array_equal(rest[beam_tip], np.arange(6 * row, 6 * (row + 1)))
    d[np.ix_(beam_tip, beam_tip)] += beam[6:, 6:]
    if row:
        assert np.array_equal(keep[:6], np.arange(6 * (row - 1), 6 * row))
        h[:6, :6] += beam[:6, :6]
        c[beam_tip, :6] += beam[6:, :6]
    if prev is not None:
        lookup[order] = np.arange(len(order))
        ix = lookup[prev]
        assert np.all(ix >= 0) and np.all(order[ix] == prev)
        j = ix < len(x)
        left, right = ix[j], ix[~j] - len(x)
        d[np.ix_(left, left)] += carry[np.ix_(j, j)]
        c[np.ix_(left, right)] += carry[np.ix_(j, ~j)]
        h[np.ix_(right, right)] += carry[np.ix_(~j, ~j)]
    chol, info = factor(d)
    if info:
        return None, None, {"strip": row, "info": info, "dof": int(rest[info - 1])}
    b = solve_triangular(chol, c, lower=True, overwrite_b=True)
    rhs[rest] = solve_triangular(chol, rhs[rest], lower=True)
    rhs[keep] -= b.T @ rhs[rest]
    h -= b.T @ b
    np.save(OUT / f"chol{row}.npy", chol)
    np.save(OUT / f"b{row}.npy", b)
    np.savez(OUT / f"index{row}.npz", rest=rest, keep=keep)
    return (
        keep,
        h,
        {
            "strip": row,
            "internal": len(rest),
            "border": len(keep),
            "bytes": chol.nbytes + b.nbytes,
            "smallest": float(min(np.diag(chol))),
        },
    )


def recover(row, rhs):
    with np.load(OUT / f"index{row}.npz") as src:
        rest, keep = src["rest"], src["keep"]
    chol = np.load(OUT / f"chol{row}.npy", mmap_mode="r")
    b = np.load(OUT / f"b{row}.npy", mmap_mode="r")
    rhs[rest] = solve_triangular(chol.T, rhs[rest] - b @ rhs[keep])


def run():
    ks = beams()
    u, f = inputs(ks)
    rhs = f.astype(float)
    records = {"strips": []}
    prev = None
    carry = None
    now = perf_counter()
    for row in reversed(range(16)):
        prev, carry, data = condense(row, prev, carry, ks[row], rhs)
        records["strips"].append(data)
        if prev is None:
            return records
    assert np.array_equal(prev, SHARED)
    chol, info = factor(carry)
    records["shared_info"] = info
    if info:
        records["dof"] = int(SHARED[info - 1])
        return records
    records["factor_bytes"] = sum(x["bytes"] for x in records["strips"]) + chol.nbytes
    records["eliminate_s"] = perf_counter() - now
    now = perf_counter()
    rhs[prev] = solve_triangular(chol.T, solve_triangular(chol, rhs[prev], lower=True))
    for row in range(16):
        recover(row, rhs)
    records["back_s"] = perf_counter() - now
    np.save(OUT / "solution.npy", rhs)
    forces = action(rhs, ks)
    for j, n in enumerate((16, 18)):
        records[n] = {"load": rel(forces[:, j], f[:, j]), "displacement": rel(rhs[:, j], u)}
    return records


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
