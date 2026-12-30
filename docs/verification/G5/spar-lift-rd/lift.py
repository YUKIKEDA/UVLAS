"""Preregistered three-coordinate local lift. No product code or I/O."""

import json
from math import factorial

import numpy as np
from numpy.polynomial.legendre import leggauss

D = np.array([1.0, -0.6, 0.05])
A = np.array([-0.3, 0.4, 0.02])
LOAD = np.array([3.0, -4.0, 7.0])
E = np.eye(3)
H = 0.0125
RHO = 1600
MU = 1e10 / 2.6
LAM = 2 * MU * 0.3 / 0.4


def window(w):
    u = np.clip((abs(w) - 0.002) / 0.004, 0, 1)
    return 1 - u**3 * (10 - 15 * u + 6 * u * u), -30 * u**2 * (1 - u) ** 2 * np.sign(w) / 0.004


def rule(n):
    x, wt = leggauss(n)
    s, ds = (1 + x) * 0.0375, wt * 0.0375
    w = np.concatenate([0.002 * x + c for c in (-0.004, 0, 0.004)])
    dw = np.tile(wt * 0.002, 3)
    v, dv = leggauss(2)
    # Coefficients and gradients have no z dependence except the free mode.
    s, w = np.meshgrid(s, w, indexing="ij")
    area = np.outer(ds, dw).ravel()
    return s.ravel(), w.ravel(), area, (1 + v) * 0.0005, dv * 0.0005


def generator(q):
    a, b, _ = q
    return np.array([[0, 0, b, 0], [0, 0, -a, 0], [-b, a, 0, 0], [0, 0, 0, 0]], dtype=float)


def series(s, w, q, d):
    g = generator(q)
    g[0, 3] = 1
    dg = generator(d)
    p = np.eye(4)
    dp = np.zeros_like(p)
    ddp = np.zeros_like(p)
    coeff = []
    for j in range(13):
        coeff.append(np.stack([p, dp, ddp]) / factorial(j))
        p, dp, ddp = p @ g, dp @ g + p @ dg, ddp @ g + 2 * dp @ dg
    coeff = np.array(coeff)[:, :, :3]
    b = np.stack([w * 0, w, w * 0 + H, w * 0 + 1], axis=1)
    powers = s[:, None] ** np.arange(13)
    d_powers = powers[:, :-1] * np.arange(1, 13)

    def apply(f, c):
        return np.einsum("nj,jkab,nb->kna", f, c, b, optimize=True)

    return (
        apply(powers, coeff),
        apply(d_powers, coeff[1:]),
        np.einsum("nj,jka->kna", powers, coeff[:, :, :, 1]),
    )


def direct(s, w, q):
    # Independent closed screw motion. Integrate the moving unit tangent.
    a, b, _ = q
    k = np.hypot(a, b)
    r = np.array([a, b, 0])
    x = k * s[:, None]
    u = np.stack([w * 0, w, w * 0 + H], axis=1)
    if k == 0:
        return u + s[:, None] * E[0], np.broadcast_to(E[0], u.shape), np.broadcast_to(E[1], u.shape)
    axis = r / k

    def rotate(v):
        return (
            np.cos(x) * v
            + np.sin(x) * np.cross(axis, v)
            + 2 * np.sin(x / 2) ** 2 * np.sum(axis * v, axis=-1, keepdims=True) * axis
        )

    p = (
        np.sin(x) / k * E[0]
        + 2 * np.sin(x / 2) ** 2 / k * np.cross(axis, E[0])
        + (x - np.sin(x)) / k * axis[0] * axis
    )
    return p + rotate(u), rotate(E[0] + np.cross(r, u)), rotate(E[1])


def field(coords, alpha, beam, base):
    s, w, z = coords
    b, bs, bw = beam
    c, dc = window(w)
    x0 = np.stack([s, w, w * 0 + H], axis=1) * base
    delta = b - x0
    pos = x0 + c[:, None] * delta
    through = E[2] * (alpha + base)
    x = pos[:, None, :] + z[None, :, None] * through
    fs = base * E[0] + c[:, None] * (bs - base * E[0])
    fw = base * E[1] + c[:, None] * (bw - base * E[1]) + dc[:, None] * delta
    return x, np.stack([fs, fw, np.broadcast_to(through, fs.shape)], axis=-1)


def contract(x, y):
    return np.sum(x * y, axis=(-1, -2))


def energy(f, volume):
    strain = (f.transpose(0, 2, 1) @ f - E) / 2
    trace = np.trace(strain, axis1=1, axis2=2)
    stress = 2 * MU * strain + LAM * trace[:, None, None] * E
    return (volume @ contract(strain, stress)) / 2, stress


def terms(j, v, a, bv, measure):
    area, w, mass = measure
    return {
        "mass": np.einsum("nz,inzk,jnzk->ij", mass, j, j),
        "kinetic": np.sum(mass[:, :, None] * v * v) / 2,
        "inertia": np.sum(mass[:, :, None] * v * a),
        "work": (area * (abs(w) < 0.002)) @ (bv @ LOAD),
    }


def compute(grid, q):
    s, w, area, z, dz = grid
    volume = area * 0.001
    mass = np.outer(area, dz) * RHO
    b, bs, bw = series(s, w, q, D)
    x, f = field((s, w, z), q[2], (b[0], bs[0], bw[0]), 1)
    v, df = field((s, w, z), D[2], (b[1], bs[1], bw[1]), 0)
    bias, ddf = field((s, w, z), 0, (b[2], bs[2], bw[2]), 0)
    j = []
    for d in E:
        rows = series(s, w, q, d)
        j.append(field((s, w, z), d[2], tuple(r[1] for r in rows), 0)[0])
    j = np.array(j)
    out = terms(j, v, bias + np.einsum("i,inzk->nzk", A, j), b[1], (area, w, mass))
    out["energy"], stress = energy(f, volume)
    c = f.transpose(0, 2, 1) @ df
    de = (c + c.transpose(0, 2, 1)) / 2
    dd = df.transpose(0, 2, 1) @ df
    out["gradient"] = volume @ contract(stress, de)
    frozen = volume @ (
        2 * MU * contract(de, de) + LAM * np.trace(de, axis1=1, axis2=2) ** 2 + contract(stress, dd)
    )
    out["tangent"] = frozen + volume @ contract(stress, f.transpose(0, 2, 1) @ ddf)
    free = np.sum(mass * (z * D[2]) ** 2) / 2
    return out, (free, frozen), x, f, b[0]


def reference(grid, q, h):
    s, w, area, z, dz = grid

    def evaluate(r):
        b, bs, bw = direct(s, w, r)
        # Blend from the free edge inward, using the reverse polynomial.
        u = np.minimum(1, (0.006 - abs(w)) / 0.004)
        c = (u**3 * (10 - 15 * u + 6 * u**2))[:, None]
        dc = (-7500 * np.sign(w) * u**2 * (1 - u) ** 2)[:, None]
        face = np.column_stack((s, w, s * 0 + H))
        x = (c * b + (1 - c) * face)[:, None, :] + z[None, :, None] * (1 + r[2]) * E[2]
        f = np.array(
            [
                c * bs + (1 - c) * E[0],
                c * bw + (1 - c) * E[1] + dc * (b - face),
                np.broadcast_to((1 + r[2]) * E[2], b.shape),
            ]
        )
        green = (np.einsum("ani,bni->nab", f, f) - E) / 2
        density = (
            MU * np.sum(green**2, axis=(1, 2)) + LAM / 2 * np.trace(green, axis1=1, axis2=2) ** 2
        )
        return x, b, 0.001 * (area @ density)

    def diff(m2, m1, z0, p1, p2):
        return (m2 - 8 * m1 + 8 * p1 - p2) / (12 * h), (-m2 + 16 * m1 - 30 * z0 + 16 * p1 - p2) / (
            12 * h * h
        )

    steps = np.arange(-2, 3) * h
    x, b, u = zip(*(evaluate(q + t * D) for t in steps), strict=True)
    v, bias = diff(*x)
    j = np.array([diff(*(evaluate(q + t * d)[0] for t in steps))[0] for d in E])
    out = terms(
        j,
        v,
        bias + np.einsum("i,inzk->nzk", A, j),
        diff(*b)[0],
        (area, w, np.outer(area, dz) * RHO),
    )
    out["gradient"], out["tangent"] = diff(*u)
    out["energy"] = u[2]
    return out


def error(actual, expected, rel=1e-5, absolute=1e-11):
    return np.max(abs(actual - expected)) / (absolute + rel * np.max(abs(expected)))


def compare(x, y, *args):
    return {k: float(error(x[k], y[k], *args)) for k in x}


def run(q):
    grid = rule(16)
    s, w, area, z, dz = grid
    actual, control, x, f, b = compute(grid, q)
    low = compute(rule(12), q)[0]
    ratios = compare(actual, low, 1e-9, 1e-12)
    diffs = [compare(actual, reference(grid, q, h)) for h in (0.002, 0.001)]
    mass = actual["mass"]
    contact = abs(w) < 0.002
    # Linear thickness interpolation extrapolated to the actual lower face.
    lower = (z[1] * x[:, 0] - z[0] * x[:, 1]) / (z[1] - z[0])
    upper = direct(s, w, q)[0]
    errors = {
        "total_mass": abs(RHO * area.sum() * dz.sum() - 0.075 * 0.012 * 0.001 * RHO),
        "trace": np.max(abs(lower[contact] - upper[contact])),
        "symmetry": np.max(abs(mass - mass.T)),
    }
    edge = np.array([-0.006, -0.002, 0.002, 0.006])
    chi, grad = window(edge)
    errors["edge"] = max(np.max(abs(chi - [0, 1, 1, 0])), np.max(abs(grad)))
    rot = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    shift = np.array([0.2, -0.1, 0.4])
    errors["rigid_trace"] = np.max(
        abs((lower[contact] @ rot.T + shift) - (b[contact] @ rot.T + shift))
    )
    errors["rigid_metric"] = np.max(
        abs((rot @ f).transpose(0, 2, 1) @ (rot @ f) - f.transpose(0, 2, 1) @ f)
    )
    if not q.any():
        errors["rigid"] = np.max(abs((rot @ f).transpose(0, 2, 1) @ (rot @ f) - E))
    det = np.min(np.linalg.det(f))
    minimum = np.min(np.linalg.eigvalsh(mass))
    outside = np.max(abs(lower[~contact] - b[~contact]))
    negative = [error(v, actual[k]) for v, k in zip(control, ("kinetic", "tangent"), strict=True)]
    ok = (
        max(errors.values()) <= 1e-12
        and minimum > 0
        and det > 0
        and max(ratios.values()) <= 1
        and all(max(d.values()) <= 1 for d in diffs)
        and (not q.any() or outside > 1e-12)
        and (not q[2] or min(negative) > 1)
    )
    return {
        "state": q.tolist(),
        "values": {k: v.tolist() for k, v in actual.items()},
        "det": det,
        "minimum": minimum,
        "errors": errors,
        "outside": outside,
        "quadrature": ratios,
        "difference": diffs,
        "negative": negative,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    rows = [
        run(np.array(q, dtype=float))
        for q in [(0, 0, 0), (0.06, 0, 0), (0, 0.04, 0), (0.06, 0.04, 0.002)]
    ]
    print(json.dumps(rows, indent=2, allow_nan=False))
    raise SystemExit(not all(r["passed"] for r in rows))
