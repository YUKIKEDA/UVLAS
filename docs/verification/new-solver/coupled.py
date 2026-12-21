"""Static two-way test. SI, symmetric flat wing, clamp at y=0. No UVLAS imports."""

import json
import sys

import numpy as np
import shell
from scipy.linalg import solve
from scipy.sparse import csr_matrix
from wing import normal_velocity


def aero(q, cells, nx, ny, wind):
    corners = q[cells[:, [0, 18, 24, 6]]]
    middle = q[cells[:, 12]]
    normal = np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 1])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    te = corners[-ny:, [1, 2]]
    far = te + np.array([128.0, 0.0, 0.0])
    wake = np.stack([te[:, 0], far[:, 0], far[:, 1], te[:, 1]], axis=1)
    a = normal_velocity(middle, normal, corners)
    a[:, -ny:] += normal_velocity(middle, normal, wake)
    gamma = solve(a, -normal @ wind)
    # Constant prescribed convecting velocity, no wake roll-up or induced drag.
    # Each ring loads its upstream and two side edges. The downstream edge
    # cancels its neighbour's upstream edge only for equal strengths.
    # Wake strength at the TE cancels the final bound edge.
    force = np.zeros_like(q)
    for k in (0, 1, 2, 3):
        following = (k + 1) % 4
        edge = 1.225 * gamma[:, None] * np.cross(wind, corners[:, following] - corners[:, k])
        if k == 1:
            edge[-ny:] = 0
        for end in [k, following]:
            np.add.at(force, cells[:, [0, 18, 24, 6][end]], edge / 2)
    if not np.isfinite(force).all() or len(gamma) != nx * ny:
        raise ArithmeticError("invalid load")
    return force, gamma


def transfer(nx, ny, panels, cells):
    # Evaluate the mid-surface at the vertices and centres of a separate grid.
    a, b = panels, 2 * panels
    x, y = [
        v.ravel()
        for v in np.meshgrid(
            np.linspace(0, nx, 2 * a + 1), np.linspace(0, ny, 2 * b + 1), indexing="ij"
        )
    ]
    i, j = np.minimum(x.astype(int), nx - 1), np.minimum(y.astype(int), ny - 1)
    depth = np.zeros((len(x), 3))
    depth[:, 0] = 1.0
    weights = shell.basis(shell.shape(2 * (x - i) - 1), shell.shape(2 * (y - j) - 1), depth)
    h = csr_matrix(
        (weights.ravel(), cells[i * ny + j].ravel(), np.arange(len(x) + 1) * 27),
        shape=(len(x), 3 * (2 * nx + 1) * (2 * ny + 1)),
    )
    ids = np.arange(len(x)).reshape(2 * a + 1, 2 * b + 1)
    target = np.array(
        [
            ids[2 * k : 2 * k + 3, 2 * col : 2 * col + 3].ravel()
            for k in range(a)
            for col in range(b)
        ]
    )
    return h, np.repeat(target, 3, axis=1)


def equilibrium(nx, ny, angle, panels=None):
    shell.NX, shell.NY = nx, ny
    shell.DX, shell.DY = 1 / nx, 1 / ny
    shell.H = 0.02
    shell.MU = 4e7
    shell.LAM = 4e7
    q, cells = shell.mesh()
    g, w, _ = shell.rule()
    fixed = np.repeat(np.arange((2 * nx + 1) * (2 * ny + 1)) % (2 * ny + 1) == 0, 3)
    wind = 20 * np.array([np.cos(angle), 0.0, np.sin(angle)])
    basis_dofs = np.flatnonzero(~np.repeat(fixed, 3))
    panels = nx if panels is None else panels
    interpolation, panels_to_nodes = transfer(nx, ny, panels, cells)
    history = []
    for step in range(40):
        edge_load, _ = aero(interpolation @ q, panels_to_nodes, panels, 2 * panels, wind)
        load = interpolation.T @ edge_load
        energy, r, _ = shell.action(q, np.zeros_like(q), cells, g, w)
        residual = r - load
        rhs = -residual.ravel()[basis_dofs]
        error = np.linalg.norm(rhs) / max(1.0, np.linalg.norm(load))
        history.append(float(error))
        if error < 1e-8:
            break
        # Assemble the exact material and geometric tangent in the original coordinates.
        f = np.einsum("eai,paj->epij", q[cells], g, optimize=True)
        s = shell.stress((f.swapaxes(-1, -2) @ f - np.eye(3)) / 2)
        h = np.einsum("epij,paj->epai", f, g, optimize=True)
        eye = np.eye(3)
        local = shell.LAM * np.einsum("epai,epbj,p->eaibj", h, h, w, optimize=True)
        local += shell.MU * np.einsum("epaj,epbi,p->eaibj", h, h, w, optimize=True)
        local += shell.MU * np.einsum(
            "pab,epij,p->eaibj", g @ g.swapaxes(-1, -2), f @ f.swapaxes(-1, -2), w, optimize=True
        )
        local += np.einsum("paj,epjk,pbk,il,p->eaibl", g, s, g, eye, w, optimize=True)
        k = np.zeros((q.size, q.size))
        for ids, ke in zip(cells, local, strict=True):
            indices = (3 * ids[:, None] + np.arange(3)).ravel()
            k[np.ix_(indices, indices)] += ke.reshape(81, 81)
        dq = np.zeros_like(q)
        dq.ravel()[basis_dofs] = solve(k[np.ix_(basis_dofs, basis_dofs)], rhs, assume_a="sym")
        if step in (0, 2):
            _, _, kd = shell.action(q, dq, cells, g, w)
            np.testing.assert_allclose(kd.ravel(), k @ dq.ravel(), atol=1e-7, rtol=1e-7)
        q += dq
    else:
        raise ArithmeticError(history)
    reaction = residual[fixed][::3].sum(axis=0)
    net = load[::3].sum(axis=0)
    if np.linalg.norm(reaction + net) > 1e-6:
        raise ArithmeticError("root reaction")
    return {
        "tip": float(q.reshape(2 * nx + 1, 2 * ny + 1, 3, 3)[nx, -1, 0, 2]),
        "lift": float(net[2]),
        "iterations": step,
        "relative_residual": history,
        "energy_J": energy,
    }


if __name__ == "__main__":
    n = int(sys.argv[1])
    if n not in (1, 2, 4):
        raise ValueError("dense verification problem only")
    results = [equilibrium(n, 2 * n, np.deg2rad(a)) for a in (0.0, 1.0, -1.0)]
    if not (abs(results[0]["tip"]) < 1e-12 and results[1]["tip"] > 0):
        raise ArithmeticError("zero or positive incidence")
    for name in ("tip", "lift"):
        np.testing.assert_allclose(results[1][name], -results[2][name], rtol=1e-8, atol=1e-11)
    print(json.dumps(results))
