"""Bound the compressed symmetric defect without assembling a wing matrix."""

import json

import numpy as np
from apply_mass import PG, permutation, right
from factor import OUT
from modes import factor


def select(tri):
    left, s, _ = np.linalg.svd(tri / np.linalg.norm(tri, axis=0), full_matrices=False)
    return left[:, s * s <= 1e-10].copy()


def remove(a, u, v):
    return subtract(subtract(a, u).T, v).T


def subtract(a, u):
    return a - u @ (u.T @ a)


class Bound:
    def __init__(self, n):
        self.shared = np.zeros(n)
        self.largest = 0.0
        self.total = 0.0

    def include(self, g, c):
        norms = np.sum(g * g, axis=0) + np.sum(c * c, axis=1)
        self.largest = max(self.largest, np.max(norms))
        self.total += np.sum(norms)
        self.shared += np.sum(c * c, axis=0)

    def result(self, s):
        norms = self.shared + np.sum(s * s, axis=0)
        return {
            "lower": np.sqrt(max(self.largest, np.max(norms))),
            "upper": np.sqrt(self.total + np.sum(norms)),
        }


def screen():
    with np.load(PG / "main-coordinates.npz") as src:
        root, common = src["root"], src["common"]
    v = select(root)
    source = factor("main")
    j = right(source["root"][:, permutation(source["common"], common)], root)
    del source
    s = j.T @ j - np.eye(len(common))
    sizes = []
    full, other = Bound(len(common)), Bound(len(common))
    for i in range(16):
        with np.load(PG / f"main{i}.npz") as data, np.load(OUT / f"main{i}.npz") as raw:
            d, b, keys = data["d"], data["b"], data["ids"]
            n = len(d)
            assert np.array_equal(keys[n:], raw["ids"][n:])
            h = right(raw["d"][:, permutation(raw["ids"][:n], keys[:n])], d)
            diff = np.zeros((n, len(common)))
            diff[:, permutation(common, keys[n:])] = raw["b"] - h @ b
            f = right(diff, root)
        u = select(d)
        sizes.append(u.shape[1])
        g = h.T @ h - np.eye(n)
        c = h.T @ f
        s += f.T @ f
        full.include(g, c)
        other.include(remove(g, u, u), remove(c, u, v))
    return {
        "private": sizes,
        "shared": v.shape[1],
        "trials": sum(sizes) + 16 * v.shape[1],
        "full": full.result(s),
        "rest": other.result(remove(s, v, v)),
    }


if __name__ == "__main__":
    print(json.dumps(screen(), indent=2, allow_nan=False))
