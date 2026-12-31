"""Integrate regenerated geometry into strip factors before projection."""

import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from batch import REAL, aux, cells, coupled, mainwing, pg, points, select
from direct_mass import rebuild
from sample import weights
from scipy.sparse import csr_matrix


def panel(data, row, p, ts):
    parts = []
    for i, j, g, mass, poly in points(row, p, n, data):
        rebuild(row, g, j)
        dm, shape = weights(g, n) if hasattr(g, "area") else (mass, poly)
        ids, mask, basis = aux(g)
        z = ids[mask]
        val, scale, coef = pg(row, g, p, i, j)
        # Depth-only compression has at most three rows per material station.
        if dm.shape[1] == 1:
            w = np.sqrt(dm[:, :, None]) * shape
        else:
            a = (np.sqrt(dm[:, :, None]) * shape).astype(float)
            w = np.linalg.qr(a, mode="r").astype(REAL)
        first = (basis[:, None, :, None] * w[:, :, None, :])[:, :, mask]
        terms = val[:, None, :] * (w @ scale.T)
        k = coef.shape[1]
        second = csr_matrix(coef.T) @ terms.reshape(-1, len(terms[0, 0])).T
        parts.append((z, first.reshape(-1, len(z)).astype(float), second.T.astype(float)))
    keys = np.unique(np.concatenate([item[0] for item in parts]))
    block = np.zeros((sum(len(item[1]) for item in parts), k + len(keys)))
    pos = 0
    for z, za, q in parts:
        section = slice(pos, pos + len(za))
        block[section, :k] = q
        block[section, k + np.searchsorted(keys, z)] = za
        pos = section.stop
    return keys, k, mainwing.thin(block)


if __name__ == "__main__":
    n = int(sys.argv[1])
    select(n)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as raw:
        free, fixed, velocity = raw["free"], raw["fixed"], raw["u"][96:].reshape(-1, 3)
    data = mainwing.contact()
    with (
        patch.object(cells, "projected", coupled.projected),
        patch.object(mainwing, "panel", panel),
    ):
        for index in range(int(sys.argv[3]), 16, 4):
            result = mainwing.row(data, free, fixed, velocity, index)
            print(json.dumps(result, allow_nan=False), flush=True)
