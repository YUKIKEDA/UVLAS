"""Project the uncondensed attachment terms, strip by strip."""

import sys
from time import perf_counter

import connected
import junction
import layers
import numpy as np
from apply_border import arrays
from junction import OUT as SOURCE
from wing_blocks import layout, mapping

from structure import OUT, N


def page(name, n, sl):
    return np.memmap(
        name, mode="r+", dtype="f8", offset=8 * n * sl.start, shape=(sl.stop - sl.start, n)
    )


def create(name, n):
    with name.open("wb") as f:
        f.truncate(n * n * 8)


def spans(n):
    for i in range(0, n, 384):
        yield slice(i, min(i + 384, n))


def collect(row, data, path, t):
    nodes, idx = layout(row)
    raw = data["raw"]
    shift = 3 * (len(t) - t.shape[1])
    size = len(raw) + shift
    create(path, size)
    a = page(path, size, slice(0, size))
    # Scalar raw PG coefficients, fixed auxiliary coefficients, free nodes, then beams.
    lookup = np.full(3 * (12576 + 16 * 1595), -1)
    base = 12576 + 1595 * row
    cols = np.r_[base : base + 1595, nodes]
    lookup[(3 * cols[:, None] + np.arange(3)).ravel()] = np.arange(3 * len(cols))
    target = np.full(N, -1)
    target[raw] = np.arange(len(raw)) + shift
    lookup[:96] = target[:96]
    control = np.zeros(len(raw))
    with np.load(junction.OUT / "wing.npz") as d:
        beam_state = d["state"][:96].astype(float)
    for name in data["files"]:
        with np.load(SOURCE / name) as src:
            ext, inner, k, c = arrays(src)
            beam = src["beam"]
        x = lookup[ext]
        y = target[61623 + inner]
        assert min(x) >= 0 and min(y) >= 0
        a[np.ix_(x, x)] += k
        a[np.ix_(x, y)] += c
        a[np.ix_(y, x)] += c.T
        extra = np.setdiff1d(beam, idx)
        if len(extra):
            control[target[extra] - shift] = beam_state[extra]
    for j in data["inner"]:
        with np.load(layers.OUT / f"block{j}.npz") as src:
            pos = target[61623 + src["idx"]]
            assert min(pos) >= 0
            a[np.ix_(pos, pos)] += src["k"]
    k = connected.beams()[row]
    sl = np.arange(max(row - 1, 0) * 6, (row + 1) * 6)
    q = target[sl]
    a[np.ix_(q, q)] += k[-len(sl) :, -len(sl) :]
    a.flush()
    return control


def project(row, t, data, path):
    raw = data["raw"]
    order = data["ids"]
    assert np.array_equal(np.sort(order), np.sort(raw))
    local = np.full(N, -1)
    local[raw] = np.arange(len(raw))
    perm = local[order]
    m, n = 3 * len(t), 3 * t.shape[1]
    d = len(raw)
    old = d + m - n
    final = OUT / f"strip{row}.bin"
    create(final, d)
    # Replace the left PG coefficients; only the right columns need projecting later.
    part = OUT / f"left{row}.bin"
    with part.open("wb") as f:
        f.truncate(n * old * 8)
    for j in range(3):
        for sl in spans(len(t.T)):
            projected = np.zeros((sl.stop - sl.start, old))
            for p in spans(len(t)):
                data0 = page(path, old, slice(3 * p.start, 3 * p.stop))
                projected += t[p, sl].T @ data0[j::3]
            left = page(part, old, slice(3 * sl.start, 3 * sl.stop))
            left[j::3] = projected
    del left, projected, data0
    with np.load(junction.OUT / "wing.npz") as src:
        u = src["state"][order].astype(float)
    force = np.empty_like(u)
    skin = connected.read(row)
    for sl in spans(d):
        ids = perm[sl]
        source = np.empty((len(ids), old))
        for i, filename, offset in ((True, part, 0), (False, path, m - n)):
            chosen = np.where((ids < n) == i)[0]
            if len(chosen):
                jj = ids[chosen] + offset
                for pos in np.unique(jj // 384):
                    subset = jj // 384 == pos
                    start_row = pos * 384
                    top = n if i else old
                    block = page(filename, old, slice(start_row, min(start_row + 384, top)))
                    source[chosen[subset]] = block[jj[subset] - start_row]
        a = np.empty((len(ids), d))
        for j in range(3):
            a[:, j:n:3] = source[:, j:m:3].copy() @ t
        a[:, n:] = source[:, m:]
        mask = ids < len(skin)
        a[mask, : len(skin)] += skin[ids[mask]]
        out = page(final, d, sl)
        out[:] = a[:, perm]
        force[sl] = out @ u
    return force


def run(row):
    start = perf_counter()
    path = OUT / f"raw{row}.bin"
    t = mapping(row)
    with np.load(OUT / f"layout{row}.npz") as data:
        drop = collect(row, data, path, t)
        f = project(row, t, data, path)
        ids = data["ids"]
        force = np.zeros(N)
        force[ids] = f
        removed = np.zeros(N)
        removed[data["raw"]] = drop
        test = removed[ids]
        mutation = np.zeros(N)
        if np.any(test):
            file = OUT / f"strip{row}.bin"
            for sl in spans(len(ids)):
                mutation[ids[sl]] = page(file, len(ids), sl) @ test
        np.savez(OUT / f"force{row}.npz", force=force, mutation=mutation)
    path.unlink()
    (OUT / f"left{row}.bin").unlink()
    print(row, perf_counter() - start, flush=True)


if __name__ == "__main__":
    for arg in sys.argv[3:]:
        run(int(arg))
