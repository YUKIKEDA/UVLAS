"""Matrix-free action on each local PG, beam and auxiliary column."""

from time import perf_counter

import mesh
import numpy as np
import pullback
from element import PAIRS


def states():
    q = np.zeros((12576 + 20320, 3, 4))
    j = np.arange(1, 37729).reshape(-1, 3)
    q[:32, :, 0] = np.cos(j[:32])
    q[32:12576, :, 2] = np.cos(j[32:])
    q[32:12576, :, 3] = 0.0002 * np.sin(j[32:])
    q[mesh.MISSING] = 0
    q[12576:, :, 1] = np.cos(np.arange(1, 60961).reshape(-1, 3))
    return q.reshape(-1, 4)


def acceleration(d2, q):
    x = np.zeros(12)
    x[-len(q) :] = q
    i, j = PAIRS
    factors = np.r_[x * x, x[i] * x[j]]
    np.add.at(factors, i, -x[i] * x[j])
    np.add.at(factors, j, -x[i] * x[j])
    return (factors @ d2.reshape(78, -1)).reshape(d2.shape[1:])


def apply(g, m, series, q):
    n = len(g.t)
    beam = 6 if g.row[0] == 0 else 12
    shape = g.shape.reshape(n * 9, -1)
    flat = q[beam:].reshape(-1, 12)
    x, dx, d2 = pullback.linearize(g, series)
    dx = dx[-beam:]
    modes = (shape @ flat).reshape(n, 9, 3, 4).transpose(0, 2, 1, 3)
    modes[:, :, :, 0] += np.einsum("knij,k->nij", dx, q[:beam, 0])
    x += modes[:, :, :, 3]
    energy, work, grad, force, k, mass, det = pullback.local_tensors(g, m, x)
    tic = perf_counter()
    result = np.zeros((len(q), 12))
    v = modes[:, :, :, :3]
    tangent = (k @ v.reshape(n, 27, 3)).reshape(n, 3, 9, 3)
    inertia = mass[:, None] @ v
    bias = mass[:, None] @ acceleration(d2, q[:beam, 0])[..., None]
    fields = np.concatenate([inertia, tangent, np.stack([grad, force], axis=-1), bias], axis=-1)
    result[:beam, :9] = dx.reshape(beam, -1) @ fields.reshape(-1, 9)
    result[beam:, :9] = (shape.T @ fields.transpose(0, 2, 1, 3).reshape(n * 9, -1)).reshape(-1, 9)
    for vector, start in [(grad, 3), (force, 9)]:
        second = pullback.polar(d2, vector)[-beam:, -beam:]
        result[:beam, start : start + 3] += second @ q[:beam, :3]
    return result, energy, work, det, perf_counter() - tic


def projected(q, actions, energy, work):
    v = q[:, :3].T @ actions
    return {
        "mass": v[:, :3],
        "tangent": v[:, 3:6],
        "internal": v[:, 6],
        "external": v[:, 7],
        "bias": v[:, 8],
        "load_tangent": v[:, 9:],
        "energy": energy,
        "work": work,
    }
