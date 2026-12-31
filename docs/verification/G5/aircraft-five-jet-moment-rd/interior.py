"""Evaluate depth products of internal fields without the skin partition."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import domain
import join
import mapped
import numpy as np
from domain import HALF, HEIGHT, RADIUS, REAR, D, G, gauss
from lines import elastic
from tensor import slots

OUT = Path(os.environ["JET_MOMENT"])
Z = 1e-4 * np.cos(np.arange(1, 22429).reshape(-1, 3))


def numbering():
    table = {}
    count = 0
    for m in join.members():
        table[m] = count + slots(m.count)
        count = table[m].max() + 1
    assert count == len(Z)
    return table


def split(m):
    if m.mid and m.part:
        return (3 - 2 * m.part) * REAR * RADIUS / (G * HALF)
    return None


def horizontal(m, i, n):
    def rule(a, b, k):
        if k == 4:
            x = split(m)
            if x is not None and a < x < b:
                left = gauss(a, x, n - 9)
                right = gauss(x, b, n - 9)
                return tuple(np.r_[low, high] for low, high in zip(left, right, strict=True))
            return gauss(a, b, n - 9)
        assert k == 11
        return gauss(a, b, 1 if np.ndim(a) == 2 else n)

    with patch.object(domain, "gauss", rule):
        grid = domain.quadrature(m, i).reshape(6, -1, 4, n)
    return grid[3, :, 0].ravel(), grid[2, :, 0].ravel(), grid[5].sum(axis=1).ravel() / (2700 * D)


def interval(m, i, x, w):
    def knots(part, j, a, b):
        s = part.local(j, a, b, 0.0)[0]
        return HEIGHT * (s[:, None] - np.array([0.25, 0.5, 0.75]))

    ends = [knots(m, i, x, w)]
    if m.mid and m.part:
        sign = 2 * m.part - 3
        y = m.horizontal(x, w)[1] + sign * REAR * RADIUS / G
        index = np.searchsorted(mapped.WEB.knots[1:-1], y)
        assert min(index) == max(index)
        ends.append(knots(mapped.WEB, index[0], y, -sign * np.ones_like(w)))
    edges = np.sort(np.column_stack([0 * w, *ends, 0 * w + D]), axis=1)
    assert min(edges[:, 0]) == 0 and max(edges[:, -1]) == D
    return gauss(edges[:, :-1, None], edges[:, 1:, None], 11)


def run(n, ribs):
    table = numbering()
    force = np.zeros_like(Z)
    mass = work = 0.0
    count = 0
    with patch.object(mapped, "numbering", lambda: table):
        for m in table:
            if bool(m.mid) != ribs:
                continue
            for i in range(m.count):
                x, w, area = horizontal(m, i, n)
                d, wt = interval(m, i, x, w)
                count += d.size
                size = d.size // len(x)
                vol = (wt * area[:, None, None]).ravel()
                mass += 2700 * vol.sum()
                long = np.repeat(x, size)
                width = np.repeat(w, size)
                for start in range(0, d.size, 2048):
                    sl = slice(start, start + 2048)
                    blocks = mapped.mapped(m, i, long[sl], width[sl], d.ravel()[sl])
                    value = sum(g[:, 1:] @ Z[ids] for ids, g in blocks)
                    load = elastic(value) * vol[sl, None, None]
                    work += np.sum(load * value)
                    for ids, g in blocks:
                        force[ids] += g[:, 1:].reshape(-1, 224).T @ load.reshape(-1, 3)
                print(m.mid, m.part, i, count, flush=True)
    np.savez(OUT / f"inside{n}-{ribs}.npz", force=force, work=work, mass=mass, count=count)


if __name__ == "__main__":
    run(int(sys.argv[1]), bool(int(sys.argv[3])))
