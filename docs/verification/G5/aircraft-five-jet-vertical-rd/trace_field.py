"""Pull current skin and front-spar motion through the line at the top of a web."""

from unittest.mock import patch

import element
import numpy as np
import upper
from nodes import skew
from pressure import H, frames
from web_transfer import displacement


def interpolants(state):
    chain, d, check = frames(*state.T)
    e = element.DIRECTIONS[:12]
    with patch.object(element, "DIRECTIONS", e):
        numerical = element.interpolate(check)
    data = []
    for row in range(16):
        local = d[row : row + 2]
        dirs = np.concatenate([e, local[None], e + local])
        with patch.object(element, "DIRECTIONS", dirs):
            now = element.interpolate(chain)

        rot = np.eye(12, dtype=complex)
        for i in range(2):
            sl = slice(6 * i + 3, 6 * i + 6)
            rot[sl, sl] -= 0.5j * H * skew(local[i, 3:])
        data.append((now, numerical, rot))
    return data


def boundary(x, y, data, coeff, *, arm=False):
    records = []
    analytic = upper.analytic

    def evaluate(g, arm):
        row = g.row[0]
        current, numerical, rot = data[row]

        def at(pair):
            with patch.object(upper, "LEFT", pair[0]), patch.object(upper, "LOG", pair[1]):
                return analytic(g, arm)

        value, jac, second = at(current)
        probe, jn, _ = at(numerical)
        n = 12 if row else 6
        hess = (second[13:] - second[:12] - second[12]) / 2
        check = (rot.T @ jn.reshape(12, -1))[-n:]
        records.append(
            (row, value, probe, jac[-n:].reshape(n, -1), hess[-n:].reshape(n, -1), check)
        )
        return value, jac, second

    with patch.object(upper, "analytic", evaluate):
        direction, back = displacement(x, y, coeff[..., 1], arm=arm)
    ((idx, ids, phi, dofs, _),) = back.__closure__[0].cell_contents
    assert np.array_equal(idx, np.arange(len(x)))
    ((_row, value, probe, jac, hess, check),) = records
    if not arm:
        raw = (phi @ coeff[ids].reshape(len(ids), 6)).reshape(*value.shape, 2)
        value += raw[..., 0]
        probe += raw[..., 0] + 1j * H * raw[..., 1]

    def reduce(load, out):
        f = load.reshape(-1, 5)
        if not arm:
            extra = phi.reshape(-1, len(ids)).T @ f.reshape(-1, 15)
            out[ids, :, :5] += extra.reshape(-1, 3, 5)
        t = out.reshape(-1, 6)[dofs]
        t[:, :2] += jac @ f[:, :2]
        geo = hess @ f[:, 0]
        t[:, 1] += geo
        t[:, 5] += geo
        oracle = check @ (f[:, 2] + 1j * H * f[:, 3])
        t[:, 2] += oracle.real
        t[:, 3] += oracle.imag / H
        t[:, 4] += jac @ f[:, 4]

    return np.stack([value, direction, probe.real, probe.imag / H], axis=-1), reduce
