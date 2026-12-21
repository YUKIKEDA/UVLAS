"""Q2 ANCF plate. Matrix-free total Lagrangian residual and directional tangent."""

import json
import resource
from time import perf_counter

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse import csr_matrix

NX, NY = 64, 44
H = 0.01
DX, DY = 1 / NX, 1 / NY
YOUNG, NU = 70e9, 0.3
MU = YOUNG / (2 * (1 + NU))
LAM = 2 * MU * NU / (1 - 2 * NU)


def shape(t):
    return np.stack([t * (t - 1) / 2, 1 - t * t, t * (t + 1) / 2], axis=-1)


def grad(t):
    return np.stack([t - 0.5, -2 * t, t + 0.5], axis=-1)


def basis(a, b, c):
    return np.einsum("pi,pj,pk->pijk", a, b, c).reshape(len(a), 27)


def rule():
    xi, w = leggauss(5)
    x, y, z = [a.ravel() for a in np.meshgrid(xi, xi, xi, indexing="ij")]
    weight = np.einsum("i,j,k->ijk", w, w, w).ravel() * DX * DY * H / 8
    depth = np.stack([np.ones_like(z), z, z * z], axis=1)
    dz = np.stack([np.zeros_like(z), np.ones_like(z), 2 * z], axis=1)
    g = np.stack(
        [
            basis(grad(x), shape(y), depth) * 2 / DX,
            basis(shape(x), grad(y), depth) * 2 / DY,
            basis(shape(x), shape(y), dz) * 2 / H,
        ],
        axis=-1,
    )
    values = basis(shape(x), shape(y), depth)
    return g, weight, 2700 * values.T @ (weight[:, None] * values)


def mesh():
    x, y = np.meshgrid(np.linspace(0, 1, 2 * NX + 1), np.linspace(0, 1, 2 * NY + 1), indexing="ij")
    q = np.zeros((x.size, 3, 3))
    q[:, 0, 0], q[:, 0, 1], q[:, 1, 2] = x.ravel(), y.ravel(), H / 2
    ids = np.arange(q.shape[0]).reshape(x.shape)
    nodes = np.array(
        [ids[2 * i : 2 * i + 3, 2 * j : 2 * j + 3].ravel() for i in range(NX) for j in range(NY)]
    )
    return q.reshape(-1, 3), (3 * nodes[:, :, None] + np.arange(3)).reshape(-1, 27)


def stress(e):
    return 2 * MU * e + LAM * np.trace(e, axis1=-2, axis2=-1)[..., None, None] * np.eye(3)


def action(q, direction, cells, g, w):
    out = np.zeros_like(q)
    tangent = np.zeros_like(q)
    energy = 0.0
    for first in range(0, len(cells), 32):
        ids = cells[first : first + 32]
        f = np.einsum("eai,paj->epij", q[ids], g, optimize=True)
        if not np.all(np.linalg.det(f) > 0):
            raise ValueError("inverted")
        df = np.einsum("eai,paj->epij", direction[ids], g, optimize=True)
        ft = f.swapaxes(-1, -2)
        strain = (ft @ f - np.eye(3)) / 2
        s = stress(strain)
        raw = ft @ df
        dp = df @ s + f @ stress((raw + raw.swapaxes(-1, -2)) / 2)
        energy += np.einsum("epij,epij,p->", strain, s, w) / 2
        for target, p in ((out, f @ s), (tangent, dp)):
            np.add.at(target, ids, np.einsum("epij,paj,p->eai", p, g, w, optimize=True))
    if not (np.isfinite(energy) and np.isfinite(out).all() and np.isfinite(tangent).all()):
        raise ArithmeticError("nonfinite")
    return float(energy), out, tangent


def mapping(cells, q):
    rng = np.random.default_rng(696)
    xy = rng.uniform(-1, 1, (2, 5000))
    z = np.ones(5000)
    a = basis(shape(xy[0]), shape(xy[1]), np.stack([z, z, z], axis=1))
    ids = cells[rng.integers(len(cells), size=len(z))]
    h = csr_matrix((a.ravel(), ids.ravel(), np.arange(len(z) + 1) * 27), shape=(len(z), len(q)))
    load = rng.normal(size=(len(z), 3))
    displacement = rng.normal(size=q.shape)
    displacement[: 3 * (2 * NY + 1)] = 0
    work = np.vdot(h @ displacement, load)
    back = h.T @ load
    gap = abs(work - np.vdot(displacement, back)) / max(1, abs(work))
    torque = np.cross(h @ q, load).sum(axis=0)
    np.testing.assert_allclose(np.cross(q, back).sum(axis=0), torque, atol=1e-10, rtol=1e-11)
    if gap > 1e-11 or abs(work + np.vdot(displacement, back)) < 1e-6:
        raise ArithmeticError("work transfer")
    return float(gap)


def run():
    q, cells = mesh()
    g, w, me = rule()
    rows = np.repeat(cells, 27, axis=1).ravel()
    cols = np.tile(cells, (1, 27)).ravel()
    m = csr_matrix((np.tile(me.ravel(), len(cells)), (rows, cols)), shape=(len(q), len(q)))
    translation = np.zeros(len(q))
    translation[::3] = 1
    np.testing.assert_allclose(translation @ (m @ translation), 2700 * H, rtol=1e-12, atol=0)
    dq = np.zeros_like(q)
    dq[:, 0] = q[:, 0]
    gap = mapping(cells, q)
    alpha = 0.002
    x = q + alpha * dq
    begin = perf_counter()
    energy, r, k = action(x, dq, cells, g, w)
    duration = perf_counter() - begin
    e = alpha + alpha**2 / 2
    c = (2 * MU + LAM) * H
    actual = np.array([energy, np.vdot(r, dq), np.vdot(k, dq)])
    expected = c * np.array([e**2 / 2, e * (1 + alpha), e + (1 + alpha) ** 2])
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=0)
    # The geometric term is necessary at the strained state.
    if np.isclose(actual[2], c * (1 + alpha) ** 2, rtol=1e-5):
        raise ArithmeticError("missing geometric tangent")
    rot = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
    rotated = action(q @ rot, dq, cells[:1], g, w)[0]
    if rotated > 1e-16:
        raise ArithmeticError("rigid motion")
    print(
        json.dumps(
            {
                "elements": len(cells),
                "free_dof": q.size - 9 * (2 * NY + 1),
                "mass_nnz": m.nnz,
                "action_s": duration,
                "relative_error": (abs(actual / expected - 1)).tolist(),
                "work_error": gap,
                "rigid_J": rotated,
                "peak_KiB": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            }
        )
    )


if __name__ == "__main__":
    run()
