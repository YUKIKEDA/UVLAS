"""Rigid-extension block and convective force, with direct 3-D velocity checks."""

import json
from unittest.mock import patch

import nodes
import numpy as np
from geometry import HALF, SCALE, B, E, K, face, initialize, normal
from motion import closed
from numpy.polynomial.legendre import leggauss

RATE = 0.1 * np.sin(np.arange(1, 103))
ACC = 0.2 * np.cos(np.arange(1, 103))
REFERENCE = 0.576762888528039077530248319370770


def material(y, u):
    c = 0.4 - y / 6
    a = u * c
    n = normal(a, y)
    p = np.stack([a + K * y, y, 0.04 * y + 0.2 * a * (c - a)], axis=-1) - HALF * n

    def derivative(v):
        return (v - (n @ v)[..., None] * n) * n[..., 2:]

    na = derivative(np.array([0.4, 1 / 30 - 0.4 * K, 0]))
    ny = derivative(np.array([1 / 30, -K / 30, 0]))
    pa = E[0] + (0.2 * (c - 2 * a))[:, None] * E[2] - HALF * na
    py = E[1] + K * E[0] + (0.04 - a / 30)[:, None] * E[2] - HALF * ny
    return p, n, 0.075 * py, -c[:, None] * pa, 0.075 * ny, -c[:, None] * na


def physical(y, u):
    c = 0.4 - y / 6

    def width(a):
        n = normal(a, y)
        return (c / 4 - a + HALF * (n[:, 0] - B * n[:, 1])) / SCALE

    start = width(c)
    length = width(c * 0) - start
    p, n, pt, pw, nt, nw = face(y, start + length * u)
    return p, n, pt, pw * length[:, None], nt, nw * length[:, None]


def points(order, map_point):
    nt, nw, nz = order
    t, dt = leggauss(nt)
    w, dw = leggauss(nw)
    z, dz = leggauss(nz)
    row, i, j = np.indices((16, nt, nw)).reshape(3, -1)
    stations = (1 + t) / 2
    time = stations[i]
    p, n, pt, pw, ntan, nwidth = map_point(0.075 * (row + time), (1 + w[j]) / 2)
    g = initialize(row, time, time * 0)
    ref, _ = closed(g, np.zeros(3))
    arm = []
    dm = []
    for x, weight in zip(z, dz, strict=True):
        depth = HALF * (x + 1)
        det = np.linalg.det(np.stack((pt + depth * ntan, pw + depth * nwidth, n), axis=-1))
        if np.min(det) <= 0:
            raise ValueError("orientation")
        mass = 1600 * HALF * weight * dt[i] * dw[j] * det / 4
        delta = p + depth * n - ref[:, :3, 3]
        eta = np.einsum("ni,nij->nj", delta, ref[:, :3, :3])
        arm.append(np.column_stack((eta, np.ones(len(g.t)))).reshape(16, nt, nw, 4))
        dm.append(mass.reshape(16, nt, nw))
    return stations, np.concatenate(arm, axis=2), np.concatenate(dm, axis=2)


def frames(state):
    g = initialize(np.minimum(np.arange(17), 15), np.r_[np.zeros(16), 1.0], np.zeros(17))
    return closed(g, np.full(3, state))[0]


def metrics(mass, force, energy, work):
    return {"mass": mass, "force": force, "energy": energy, "work": work}


def assembly(chain, rule):
    t, arm, dm = rule
    moment = np.einsum("etw,etwi,etwj->etij", dm, arm, arm)
    with patch.object(nodes, "TIMES", t):
        derivatives = nodes.expansion(chain)[..., :3, :]
    jac = derivatives[1, :102].reshape(102, -1)
    weighted = (derivatives[1, :102] @ moment).reshape(102, -1)
    mass = weighted @ jac.T
    bias = weighted @ derivatives[2, -1].ravel()
    force = mass @ ACC + bias
    return metrics(mass, force, RATE @ mass @ RATE / 2, RATE @ force), mass @ ACC


def direct(chain, rule, h):
    t, arm, dm = rule

    def sample(tau):
        directions = np.vstack((np.eye(102), RATE + tau * ACC / 2)).reshape(-1, 17, 6)
        with patch.object(nodes, "TIMES", t), patch.object(nodes, "DIRECTIONS", directions):
            pose = nodes.compare_pose(chain, tau)
        return np.einsum("netij,etwj->netwi", pose, arm)

    a, b, c, d, e = [sample(k * h) for k in (-2, -1, 0, 1, 2)]
    vel = (8 * (d - b) - (e - a)) / (12 * h)
    acc = (16 * ((d[-1] - c[-1]) + (b[-1] - c[-1])) - ((e[-1] - c[-1]) + (a[-1] - c[-1]))) / (
        12 * h * h
    )
    mass = np.zeros((102, 102))
    force = np.zeros(102)
    for j in range(16):
        block = slice(6 * j, 6 * j + 12)
        op = vel[block, j].reshape(12, -1)
        weighted = (vel[block, j] * dm[j, :, :, None]).reshape(12, -1)
        mass[block, block] += weighted @ op.T
        force[block] += weighted @ acc[j].ravel()
    energy = np.einsum("etw,etwi,etwi->", dm, vel[-1], vel[-1]) / 2
    work = np.einsum("etw,etwi,etwi->", dm, vel[-1], acc)
    return metrics(mass, force, energy, work)


def maximum(x):
    return float(np.max(abs(x)))


def errors(actual, ref, rel):
    return {k: maximum(x - ref[k]) / (1e-11 + rel * maximum(ref[k])) for k, x in actual.items()}


def check(state):
    chain = frames(state)
    order = (12, 12, 4)
    coarse, _ = assembly(chain, points((8, 8, 3), material))
    high, frozen = assembly(chain, points(order, material))
    mass = high["mass"]
    s = np.sqrt(np.diag(mass))
    scaled = mass / np.outer(s, s)
    np.linalg.cholesky(scaled)
    trans = np.tile(np.vstack([E, np.zeros_like(E)]), (17, 1))
    physical_mass = trans.T @ mass @ trans
    mass_error = maximum(physical_mass - REFERENCE * E)
    symmetry = maximum(mass - mass.T)
    quad = errors(coarse, high, 1e-8)
    rule = points(order, physical)
    refs = [direct(chain, rule, h) for h in (0.002, 0.001)]
    diff = [errors(high, r, 1e-6) for r in refs]
    negative = [errors({"force": frozen}, r, 1e-6)["force"] for r in refs]
    ok = (
        max(mass_error, symmetry) <= 1e-11
        and max(quad.values()) <= 1
        and min(negative) > 1
        and all(max(r.values()) <= 1 for r in diff)
    )
    return {
        "state": state,
        "mass": physical_mass.tolist(),
        "symmetry": symmetry,
        "translation_error": mass_error,
        "condition_scaled": np.linalg.cond(scaled),
        "kinetic": high["energy"],
        "work": high["work"],
        "peak_force": maximum(high["force"]),
        "quadrature": quad,
        "difference": diff,
        "negative": negative,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    results = [check(i) for i in (0, 1)]
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(not all(r["passed"] for r in results))
