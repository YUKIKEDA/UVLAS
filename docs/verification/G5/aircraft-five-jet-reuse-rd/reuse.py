"""Pack and apply the reference action twice for each strip."""

import os
import sys
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import bonded
import cells
import coupled
import horizontal
import jets
import join
import numpy as np
import split
import tail
from assemble import spaces
from attachment import Beam, columns
from elastic import basis
from jet_shape import R

OUT = Path(os.environ["JET_REUSE"])
A, B = np.triu_indices(24)
SELECT = [3, 4, 5, 6, 7, 8, 1, 2]


def expand(upper):
    k = np.empty((len(upper), 24, 24))
    k[:, A, B] = k[:, B, A] = upper
    return k


def pack(g, kernel):
    k = np.concatenate([kernel(chunk) for chunk in jets.chunks(g)])
    upper = k[:, A, B].copy()
    assert expand(upper).tobytes() == k.tobytes()
    return upper


def wing(rows):
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as src:
        skin = join.Skin(src)
    skin.vol = skin.vol.astype(R)
    skin.f = skin.f.astype(R)
    beam = Beam()
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    for row in rows:
        wing_strip(row, skin, beam)


def wing_strip(row, skin, beam):
    stations = coupled.stations(row)
    series = beam.series(row, stations)
    regions = split.divided if row == 0 else cells.regions

    def grids():
        for p in range(5):
            for i, j, g in regions(row, p, stations):
                jets.rebuild(row, g, j)
                yield (row, p, i, j), g

    start = perf_counter()
    cache = {idx: pack(g, jets.compressed) for idx, (_, g) in enumerate(grids())}
    prepare = perf_counter() - start

    def apply():
        skin.f.fill(0)
        skin.vol.fill(0)
        work = R(0)
        for idx, (key, g) in enumerate(grids()):
            dx, _ = columns(row, g, series)
            work += bonded.region(skin, g, key, dx, expand(cache[idx]))
        return skin.reduce(), work

    repeat(f"wing{row}", cache, prepare, apply)


def aft(rows):
    coords, kernel = horizontal.kernels(16)
    u = tail.states()[:, 3:]
    for row in rows:
        aft_strip(row, u, coords, kernel)


def aft_strip(row, u, coords, kernel):
    core, bound = spaces(tail.COMMON, "tail", row, 0)
    local = []
    for p in range(5):
        with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
            local.append((src["keys"], src["q"]))
    start = perf_counter()
    cache = {}
    for p in range(5):
        for cell in range(16):
            g, x, *_ = coords(row, p, cell)
            g.t = x
            cache[p, cell] = pack(g, kernel)
    prepare = perf_counter() - start
    np.save(OUT / f"upper{row}.npy", np.stack(list(cache.values())))

    def apply():
        q = core @ u[tail.inside(row)] + bound @ u[:468]
        out = np.zeros_like(q)
        work = 0.0
        pos = 0
        for p, (keys, coef) in enumerate(local):
            block = slice(pos, pos + coef.shape[1])
            pos = block.stop
            for cell in range(16):
                g, x, y, dx, dy, _ = coords(row, p, cell)
                phi = basis(keys, coef, cell, x, y, du=dx, dv=dy, g=g)[:, SELECT]
                field = phi @ q[block]
                k = expand(cache[p, cell])
                action = (k @ field.reshape(-1, 24, 1)).reshape(-1, 8, 3)
                work += np.sum(action * field)
                out[block] += phi.reshape(-1, coef.shape[1]).T @ action.reshape(-1, 3)
        f = np.zeros_like(u)
        f[:468] = bound.T @ out
        f[tail.inside(row)] = core.T @ out
        return f.ravel(), work

    repeat(f"tail{row}", cache, prepare, apply)


def repeat(name, cache, prepare, apply):
    times = []
    loads = []
    works = []
    for _ in range(2):
        now = perf_counter()
        f, w = apply()
        times.append(perf_counter() - now)
        loads.append(f.copy())
        works.append(w)
    print(name, prepare, times, flush=True)
    np.savez(
        OUT / f"{name}.npz",
        load=loads,
        work=works,
        prepare=prepare,
        times=times,
        storage=sum(x.nbytes for x in cache.values()),
    )


if __name__ == "__main__":
    worker = int(sys.argv[3])
    with patch.object(cells, "projected", coupled.projected):
        if worker == 3:
            aft(range(7))
        else:
            wing(range(worker, 16, 3))
