"""Reference tangent of the lifted full skin, relaxed over nested PG subspaces."""

import json

import numpy as np
from geometry import HALF, SCALE, B, E, initialize, normal, tr
from mechanics import LAW, gradient
from motion import apply, jets, prepare
from numpy.polynomial.legendre import leggauss


def panel(row, width, order):
    nt, nw, nz = order
    v, dt = leggauss(nt)
    r, dw = leggauss(nw)
    t = (1 + v) / 2
    y = 0.075 * (row + t)
    c = 0.4 - y / 6

    def cut(j):
        a = j * c / 4
        n = normal(a, y)
        return (c / 4 - a + HALF * (n[:, 0] - B * n[:, 1])) / SCALE

    end = 0.002 + width
    bounds = np.stack(
        (
            cut(4),
            cut(3),
            cut(2),
            0 * t - end,
            0 * t - 0.002,
            cut(1),
            0 * t + 0.002,
            0 * t + end,
            cut(0),
        )
    )
    if np.min(np.diff(bounds, axis=0)) <= 0:
        raise ValueError("inconsistent partition")
    m, i, k = np.indices((8, nt, nw)).reshape(3, -1)
    left, right = bounds[m, i], bounds[m + 1, i]
    w = left + (right - left) * (1 + r[k]) / 2
    g = prepare(initialize(i * 0 + row, t[i], w))
    g.area = dt[i] * dw[k] * (right - left) / 4
    a = np.clip((abs(w) - 0.002) / width, 0, 1)
    g.chi = (1 - a**3 * (10 - 15 * a + 6 * a * a))[:, None]
    g.slope = (-30 * a * a * (1 - a) ** 2 * np.sign(w) / width)[:, None]
    g.z, g.dz = leggauss(nz)
    return g


def modes(g, z):
    # 3 scalar modes times two span hats and the 3 Cartesian axes.
    transverse = np.array([-1.0, B, 0]) / SCALE / 0.1
    beta = (g.p + HALF * g.n) @ transverse + 0.1 / SCALE / 0.1
    bt = (g.pt + HALF * g.nt) @ transverse
    bw = (g.pw + HALF * g.nw) @ transverse
    remaining = 1 - g.chi[:, 0]
    dw = -g.slope[:, 0]
    scale = (z - HALF * remaining) / 0.001
    base = np.stack((remaining, remaining * beta, scale * g.n[:, 2]), axis=1)
    dt = np.stack((remaining * 0, remaining * bt, scale * g.nt[:, 2]), axis=1)
    du = np.stack(
        (dw, dw * beta + remaining * bw, scale * g.nw[:, 2] - 0.5 * dw * g.n[:, 2]), axis=1
    )
    dz = np.zeros_like(base)
    dz[:, 2] = g.n[:, 2] / 0.001
    fields = []
    for hat, slope in ((1 - g.t, -1), (g.t, 1)):
        v = hat[:, None]
        fields.append(np.stack((slope * base + v * dt, v * du, v * dz), axis=-1))
    return np.concatenate(fields, axis=1)


def packed(a):
    return np.stack(
        (
            a[..., 0, 0],
            a[..., 1, 1],
            a[..., 2, 2],
            a[..., 1, 2] + a[..., 2, 1],
            a[..., 0, 2] + a[..., 2, 0],
            a[..., 0, 1] + a[..., 1, 0],
        ),
        axis=-1,
    )


def quadrature(g):
    beam = []
    for direction in E[:2]:
        p, dp = jets(g, np.zeros(3), direction)
        beam.append(gradient(apply(g, p[1], dp[1], 0), 0))
    prescribed = np.stack(beam, axis=1)
    for j, degrees in enumerate([0, 45, -45, 90, 90, -45, 45, 0]):
        angle = np.deg2rad(degrees)
        c, s = np.cos(angle), np.sin(angle)
        axes = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for r, weight in zip(g.z, g.dz, strict=True):
            depth = 0.000125 * (j + (1 + r) / 2)
            jac = np.stack((g.pt + depth * g.nt, g.pw + depth * g.nw, g.n), axis=-1)
            vol = g.area * weight * 0.0000625 * np.linalg.det(jac)
            if np.min(vol) <= 0:
                raise ValueError("volume")
            pull = np.linalg.inv(jac) @ axes
            shape = modes(g, depth) @ pull
            # Material-frame displacement gradient for unit global components.
            rank_one = (
                tr(axes)[:, None, :, :].transpose(0, 1, 3, 2)[..., None]
                * shape[:, :, None, None, :]
            )
            field = packed(rank_one).reshape(len(vol), 18, 6)
            forcing = packed(tr(axes)[:, None] @ prescribed @ pull[:, None])
            yield vol, np.concatenate((field, forcing), axis=1)


def calculate(width, order):
    n = 17 * 9
    k = np.zeros((n + 2, n + 2))
    saved = []
    for row in range(16):
        g = panel(row, width, order)
        indices = np.r_[9 * row : 9 * row + 18, n : n + 2]
        block = np.zeros((20, 20))
        chunks = []
        for vol, eps in quadrature(g):
            weighted = eps * np.sqrt(vol)[:, None, None]
            operator = weighted.transpose(1, 0, 2).reshape(20, -1)
            block += operator @ (weighted @ LAW).transpose(1, 0, 2).reshape(20, -1).T
            chunks.append(operator)
        saved.append((indices, chunks))
        k[np.ix_(indices, indices)] += block

    result = []
    for count in (0, 3, 9):
        ids = np.array([i for i in range(9, n) if i % 9 < count], dtype=int)
        state = np.zeros((n + 2, 2))
        state[n:] = np.eye(2)
        condition = 1.0
        residual = 0.0
        if count:
            lhs = k[np.ix_(ids, ids)]
            rhs = -k[ids, n:]
            diagonal = np.sqrt(np.diag(lhs))
            scaled = lhs / np.outer(diagonal, diagonal)
            np.linalg.cholesky(scaled)
            condition = np.linalg.cond(scaled)
            state[ids] = np.linalg.solve(scaled, rhs / diagonal[:, None]) / diagonal[:, None]
            residual = np.max(
                np.linalg.norm(lhs @ state[ids] - rhs, axis=0)
                / (1e-12 + 1e-8 * np.linalg.norm(rhs, axis=0))
            )
        reduced = (k[n:] @ state).diagonal()
        integrated = np.zeros(2)
        for ids_row, chunks in saved:
            for operator in chunks:
                strain = (state[ids_row].T @ operator).reshape(2, -1, 6)
                integrated += np.sum(strain * (strain @ LAW), axis=(1, 2))
        check = abs(reduced - integrated) / (1e-10 + abs(integrated) * 1e-6)
        result.append(
            {
                "modes": len(ids),
                "condition": condition,
                "residual": residual,
                "stiffness": reduced.tolist(),
                "reintegrated": integrated.tolist(),
                "agreement": float(np.max(check)),
            }
        )
    return result


def run():
    records = []
    ok = True
    for width in (0.001, 0.002, 0.004, 0.006):
        low = calculate(width, (8, 12, 2))
        high = calculate(width, (12, 16, 3))
        a, b = (np.array([r["stiffness"] for r in rows]) for rows in (low, high))
        ratio = np.max(abs(a - b) / (1e-10 + 1e-6 * abs(b)))
        success = all(max(r["agreement"], r["residual"]) <= 1 for r in low + high)
        success = (
            success
            and all(np.all(x > 0) and np.all(np.diff(x, axis=0) <= 0) for x in (a, b))
            and ratio <= 1
        )
        records.append(
            {"width": width, "low": low, "high": high, "quadrature": ratio, "passed": bool(success)}
        )
        ok = ok and success
    values = np.array([[r["stiffness"] for r in row["high"]] for row in records])
    return {
        "ratios": (values.max(axis=0) / values.min(axis=0)).tolist(),
        "records": records,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["passed"])
