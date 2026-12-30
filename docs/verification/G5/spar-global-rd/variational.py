"""Whole-chord reference-energy extension, not a replacement for the PG dictionary."""

import json

import numpy as np
from geometry import HALF, SCALE, B, E, K, initialize, mv, normal, tr
from mechanics import LAW
from motion import closed, jets, prepare
from numpy.polynomial.legendre import legder, leggauss, legval
from scipy.linalg import cho_solve_banded, cholesky_banded
from width import packed

DEG = 6
SIZE = 3 * (2 + 6 * DEG)
FREE = 32 * SIZE


def bound(y, side):
    f = float(side < 0)
    c = 0.4 - y / 6
    n = normal(f * c, y)
    dp = -0.075 * 0.2 * (1 - 2 * f) / 6
    raw = np.array([-dp, K * dp - 0.075 * f / 180, 0])
    dn = (raw - (n @ raw)[:, None] * n) * n[:, 2:]
    edge = ((0.25 - f) * c + HALF * (n[:, 0] - B * n[:, 1])) / SCALE
    derivative = (-0.075 * (0.25 - f) / 6 + HALF * (dn[:, 0] - B * dn[:, 1])) / SCALE
    return edge, derivative


def region(row, side, order):
    nt, nw, _ = order
    t, wt = leggauss(nt)
    w, ww = leggauss(nw)
    i, j = np.indices((nt, nw)).reshape(2, -1)
    t = (1 + t[i]) / 2
    a = side * 0.002 if side else -0.002
    end = bound(0.075 * (row + t), side)[0] if side else 0.002
    span = end - a
    g = prepare(initialize(i * 0 + row, t, a + (1 + w[j]) * span / 2))
    g.area = abs(span) * wt[i] * ww[j] / 4
    return g


def transverse(g, side):
    value = np.zeros((len(g.t), 2 + (3 * DEG if side else 0)))
    value[:, :2] = 1
    dw = np.zeros_like(value)
    dt = np.zeros_like(value)
    if side:
        edge, rate = bound(0.075 * (g.row + g.t), side)
        span = edge - side * 0.002
        r = (g.w - side * 0.002) / span
        for k in range(1, DEG + 1):
            leg = np.eye(k + 1)[k]
            slot = slice(2 + 3 * (k - 1), 2 + 3 * k)
            value[:, slot] = (legval(2 * r - 1, leg) - (-1) ** k)[:, None]
            derivative = 2 * legval(2 * r - 1, legder(leg)) / span
            dw[:, slot] = derivative[:, None]
            dt[:, slot] = (-r * rate * derivative)[:, None]
    return value, dt, dw


def extend(g):
    ref, dp = closed(g, np.zeros(3))
    inv = tr(ref[:, :3, :3])
    arm = mv(inv, g.n)
    dt = mv(inv, g.nt - mv(dp[:, :3, :3], arm))
    dw = mv(inv, g.nw)
    base = []
    slopes = []
    for d in E[:2]:
        poses, rates = jets(g, np.zeros(3), d)
        p = poses[1]
        r = p[:, :3, :3]
        dr = rates[1, :, :3, :3]
        base.append(
            np.stack(
                (
                    p[:, :3, 3] + mv(r, g.eta),
                    rates[1, :, :3, 3] + mv(dr, g.eta) + mv(r, g.etat),
                    mv(r, g.etaw),
                ),
                axis=2,
            )
        )
        slopes.append(np.stack((mv(r, arm), mv(dr, arm) + mv(r, dt), mv(r, dw)), axis=2))
    return np.stack(base, axis=1), np.stack(slopes, axis=1)


def coefficients(side):
    offset = 6 + (9 * DEG if side > 0 else 0)
    return np.r_[0:6, offset : offset + (9 * DEG if side else 0)]


def operator(g, side, order):
    v, dt, dw = transverse(g, side)
    power = np.r_[1, 2, np.tile([0, 1, 2], DEG if side else 0)]
    base, slope = extend(g)
    t = g.t[:, None]
    time = ((1 - t, -1), (4 * t * (1 - t), 4 - 8 * t), (t, 1))
    z, dz = leggauss(order[2])
    n = 3 * len(power) * 3 + 2
    block = np.zeros((n, n))
    for j, degrees in enumerate([0, 45, -45, 90, 90, -45, 45, 0]):
        a = np.deg2rad(degrees)
        c, s = np.cos(a), np.sin(a)
        axes = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for h, weight in zip(z, dz, strict=True):
            d = (j + (h + 1) / 2) / 8
            length = d * 0.001
            jac = np.stack([g.pt + g.nt * length, g.pw + g.nw * length, g.n], axis=2)
            vol = weight * 0.0000625 * g.area * np.linalg.det(jac)
            if np.min(vol) <= 0:
                raise ValueError("orientation")
            pull = np.linalg.inv(jac) @ axes
            fields = []
            for hat, der in time:
                fields.append(
                    np.stack(
                        (
                            (hat * dt + der * v) * d**power,
                            hat * dw * d**power,
                            hat * v * power * d ** (power - 1) * 1000,
                        ),
                        axis=2,
                    )
                )
            shape = np.concatenate(fields, axis=1) @ pull
            gradient = axes[:, None, :, :, None] * shape[:, :, None, None, :]
            modes = packed(gradient).reshape(len(t), n - 2, 6)
            field = base + length * slope
            forcing = packed(
                tr(axes)[:, None]
                @ np.concatenate([field[:, :, :, 1:], slope[:, :, :, :1]], axis=3)
                @ pull[:, None]
            )
            eps = np.concatenate([modes, forcing], axis=1) * np.sqrt(vol)[:, None, None]
            block += (
                eps.transpose(1, 0, 2).reshape(n, -1)
                @ (eps @ LAW).transpose(1, 0, 2).reshape(n, -1).T
            )
    return block


def assemble(order):
    k = np.zeros((FREE + 2, FREE + 2))
    for row in range(16):
        for side in (-1, 0, 1):
            g = region(row, side, order)
            sub = coefficients(side)
            indices = np.concatenate(
                [sub + (2 * row + i - 1) * SIZE for i in range(3)] + [np.arange(FREE, FREE + 2)]
            )
            block = operator(g, side, order)
            used = indices >= 0
            idx = indices[used]
            k[np.ix_(idx, idx)] += block[np.ix_(used, used)]
    return (k + k.T) / 2


def tip():
    out = np.zeros((6, FREE + 2))
    for i, side in enumerate((1, -1)):
        y = np.array([1.2])
        g = prepare(initialize(np.array([15]), np.array([1.0]), bound(y, side)[0]))
        b, s = extend(g)
        target = out[i * 3 : i * 3 + 3]
        target[:, -2:] = (b[0, :, :, 0] + HALF * s[0, :, :, 0]).T
        units = transverse(g, side)[0][0] * 0.5 ** np.r_[1, 2, np.tile([0, 1, 2], DEG)]
        target[:, FREE - SIZE + coefficients(side)] = np.kron(units, E)
    return out


def solve(k, p, bubble, observe):
    slots = np.r_[0 : 6 + 9 * p, 6 + 9 * DEG : 6 + 9 * DEG + 9 * p]
    ids = np.concatenate([i * SIZE + slots for i in range(int(not bubble), 32, 1 if bubble else 2)])
    a = k[np.ix_(ids, ids)]
    coupling = k[ids, -2:]
    diag = np.sqrt(np.diag(a))
    width = min(3 * len(slots), len(ids))
    band = np.zeros((width, len(ids)))
    for i in range(width):
        band[i, : len(ids) - i] = np.diag(a, -i) / (diag[i:] * diag[: len(ids) - i])
    factor = cholesky_banded(band, lower=True)
    shift = np.zeros_like(coupling)
    shift[-len(slots) + 2, :] = 0.0001

    def relax(b):
        rhs = -coupling - a @ b
        x = cho_solve_banded((factor, True), rhs / diag[:, None]) / diag[:, None]
        residual = np.max(
            np.linalg.norm(a @ x - rhs, axis=0) / (1e-12 + 1e-7 * np.linalg.norm(rhs, axis=0))
        )
        return x + b, residual

    def stiffness(x):
        return np.diag(k[-2:, -2:] + 2 * coupling.T @ x + x.T @ (a @ x))

    x, r = relax(0 * shift)
    y, s = relax(shift)

    def difference(v, w):
        return float(np.max(abs(v - w)) / (1e-10 + 1e-5 * np.max(abs(v))))

    stiffness_x = stiffness(x)
    displacement = observe[:, -2:] + observe[:, ids] @ x
    return {
        "p": p,
        "span_degree": 1 + int(bubble),
        "count": len(ids),
        "stiffness": stiffness_x.tolist(),
        "tip": displacement.T.tolist(),
        "residual": max(r, s),
        "field_error": difference(x, y),
        "lift_error": difference(stiffness_x, stiffness(y)),
        "negative": difference(stiffness(shift), stiffness(0 * shift)),
    }


def run():
    observe = tip()

    def sample(order):
        k = assemble(order)
        return [solve(k, p, b, observe) for b in (False, True) for p in (1, 2, 4, 6)]

    low = sample((6, 10, 2))
    high = sample((10, 14, 3))

    def values(rows):
        return np.array([r["stiffness"] for r in rows])

    a = values(low)
    b = values(high)
    err = np.max(abs(a - b) / (1e-10 + 1e-5 * abs(b)))
    ok = all(
        max(r["residual"], r["field_error"], r["lift_error"]) <= 1 and r["negative"] > 1
        for r in low + high
    )
    ok = ok and err <= 1
    for modes in (a, b):
        matrix = modes.reshape(2, 4, 2)
        ok = (
            ok
            and np.min(matrix) > 0
            and all(np.all(np.diff(matrix, axis=i) <= 1e-10 + 1e-5 * matrix.max()) for i in (0, 1))
        )
    displacements = np.array([r["tip"] for r in high])
    changes = []
    for i in (-2, 3):
        diff = np.linalg.norm(displacements[i] - displacements[-1], axis=1) / np.linalg.norm(
            displacements[-1], axis=1
        )
        changes.append({"stiffness": abs(b[i] / b[-1] - 1).tolist(), "tip": diff.tolist()})
    converged = max(max(x[k]) for x in changes for k in ("stiffness", "tip")) <= 0.05
    return {
        "low": low,
        "high": high,
        "changes": changes,
        "integration": float(err),
        "verified": bool(ok),
        "converged": bool(ok and converged),
    }


if __name__ == "__main__":
    result = run()
    print(json.dumps(result, allow_nan=False, indent=2))
    raise SystemExit(not result["converged"])
