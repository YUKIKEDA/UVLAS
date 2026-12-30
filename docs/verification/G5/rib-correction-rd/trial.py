"""Work, stiffness and inertia of a three-face enrichment of the middle rib."""

import json
import sys
from pathlib import Path

import material_lines
import numpy as np
from shape import FRONT, HALF, D, basis, corrected, geometry, limits, points

MU = 70e9 / 2.66
LAMBDA = 2 * MU * 0.33 / 0.34


def fields(pts, shape, state):
    x, y, _ = pts.T
    theta, alpha, beta = state[:3]
    c, h = np.cos(theta), np.sin(theta)
    X, Y, Z = np.eye(3)
    rotation = np.array([X, [0, c, -h], [0, h, c]])
    spin = np.array([[0, 0, 0], [0, -h, -c], [0, c, -h]])
    angular = np.array([[0, 0, 0], [0, -c, h], [0, -h, -c]])
    _, _, g, dg, _, _ = geometry(pts)
    a = Z[:, None] * (X - FRONT * Y)
    b = Y[None, :, None] * dg[:, None]
    interior = shape @ state[3:].reshape(-1, 3)
    F = rotation + alpha * a + beta * b + interior[:, 1:].transpose(0, 2, 1)
    velocity = np.stack([pts @ spin.T, (x - limits(y)[0])[:, None] * Z, g[:, None] * Y], axis=2)
    jac = np.stack([np.broadcast_to(spin, F.shape), np.broadcast_to(a, F.shape), b], axis=1)
    return F, velocity, jac, angular


def mass_matrix(v, phi, vol):
    data = np.zeros((675, 675))
    dm = 2700 * vol
    data[:3, :3] = np.einsum("nij,nik,n->jk", v, v, dm)
    data[3:, 3:] = np.kron(phi.T @ (phi * dm[:, None]), np.eye(3))
    data[:3, 3:] = np.einsum("nij,nk,n->jki", v, phi, dm, optimize=True).reshape(3, -1)
    data[3:, :3] = data[:3, 3:].T
    return data


def law(e):
    return 2 * MU * e + LAMBDA * np.trace(e, axis1=1, axis2=2)[:, None, None] * np.eye(3)


def action(vol, shape, state, direction):
    F, _, jac, angular = state
    dF = np.einsum("nkij,k->nij", jac, direction[:3]) + (
        shape[:, 1:] @ direction[3:].reshape(-1, 3)
    ).transpose(0, 2, 1)
    e = (F.transpose(0, 2, 1) @ F - np.eye(3)) / 2
    stress = law(e)
    f = F.transpose(0, 2, 1) @ dF
    de = (f + f.transpose(0, 2, 1)) / 2

    def project(p):
        first = np.einsum("nij,nkij,n->k", p, jac, vol)
        last = np.einsum("nij,njk,n->ki", p, shape[:, 1:], vol, optimize=True)
        return np.r_[first, last.ravel()]

    force = project(F @ stress)
    tangent = project(dF @ stress + F @ law(de))
    tangent[0] += direction[0] * np.einsum("nij,ij,n->", F @ stress, angular, vol)
    return direction @ force, direction @ tangent


def run(path, order=6):
    pg = basis(path)
    data = np.array(list(points(order)))
    pts, vol = data[:, :3], data[:, 3]
    shape = corrected(pts, pg)
    state = np.r_[0.12, 0.0004, -0.0003, 1e-8 * np.sin(np.arange(1, 673))]
    master = np.r_[0.2, 0.04, -0.05, np.zeros(672)]
    inside = np.r_[np.zeros(3), 1e-4 * np.cos(np.arange(1, 673))]
    base = fields(pts, shape, state)
    det = float(np.min(np.linalg.det(base[0])))
    m = mass_matrix(base[1], shape[:, 0], vol)
    eig = np.linalg.eigvalsh(m)
    weights = 2700 * vol.sum()
    lo, hi = limits(0.6)
    exact = (hi - lo) * 2 * HALF * D * 2700
    mass_error = abs(weights / exact - 1)
    calculated = []
    independent = []
    for d in [master, inside, master + inside]:
        calculated.append([d @ m @ d, *action(vol, shape, base, d)])
        independent.append(material_lines.compare(pts, vol, pg, state, d))
    calc, ref = np.array(calculated), np.array(independent)
    scale = 1e-9 + 1e-5 * abs(ref)
    ratios = abs(calc - ref) / scale
    missing = (abs(calc[0] + calc[1] - ref[2]) / scale[2])[[0, 2]]
    return {
        "mass": weights,
        "relative_mass": mass_error,
        "extremes": eig[[0, -1]].tolist(),
        "det": det,
        "calculated": calc.tolist(),
        "direct": ref.tolist(),
        "ratio": ratios.tolist(),
        "omitted": missing.tolist(),
        "verified": bool(mass_error < 1e-8 and eig[0] > 0 and det > 0 and ratios.max() <= 1),
        "detected": bool(min(missing) > 1),
    }


if __name__ == "__main__":
    result = run(Path(sys.argv[1]))
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not (result["verified"] and result["detected"]))
