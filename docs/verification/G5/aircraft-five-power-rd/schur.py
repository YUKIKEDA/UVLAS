"""Test both shifted forms at the fixed threshold using strip elimination."""

import json
from unittest.mock import patch

import numpy as np
import screen
from scipy.linalg import cho_solve, eigh


class Shift:
    def __init__(self, n, sign):
        self.sign = sign
        self.reduction = np.zeros((n, n))
        self.norm = np.eye(n)
        self.pivot = np.inf

    def include(self, g, c):
        a = np.eye(len(g)) + self.sign * g
        b = self.sign * c
        chol = np.linalg.cholesky(a)
        self.pivot = min(self.pivot, np.diag(chol).min())
        q = cho_solve((chol, True), b)
        self.reduction += b.T @ q
        self.norm += q.T @ q

    def result(self, s):
        t = np.eye(len(s)) + self.sign * s - self.reduction
        val, y = eigh((t + t.T) / 2, subset_by_index=[0, 0])
        y = y[:, 0]
        residual = np.linalg.norm(t @ y - val[0] * y)
        assert abs(val[0]) > max(1e-12, 100 * residual)
        ratio = self.sign * (val[0] / (y @ self.norm @ y) - 1)
        if val[0] < 0:
            assert abs(ratio) > 1
        return {
            "pivot_min": self.pivot,
            "schur_min": val[0],
            "residual": residual,
            "rayleigh_ratio": ratio,
        }, y


class Decision:
    def __init__(self, n):
        self.shifts = {sign: Shift(n, sign) for sign in (-1, 1)}

    def include(self, g, c):
        for shift in self.shifts.values():
            shift.include(g / 1e-8, c / 1e-8)

    def result(self, s):
        return {k: v.result(s / 1e-8)[0] for k, v in self.shifts.items()}


def check():
    x = np.arange(13 * 13).reshape(13, 13)
    e = np.cos(x + x.T) / 10
    e[:4, 4:9] = e[4:9, :4] = 0.0
    e[10, 10] = 1.3
    errors = []
    for sign in (-1, 1):
        m = Shift(4, sign)
        for k in [slice(4), slice(4, 9)]:
            m.include(e[k, k], e[k, 9:])
        report, y = m.result(e[9:, 9:])
        z = np.eye(len(e)) + sign * e
        p = -np.linalg.solve(z[:9, :9], z[:9, 9:] @ y)
        v = np.r_[p, y]
        assert (np.linalg.eigvalsh(z)[0] > 0) == (report["schur_min"] > 0)
        errors.append(abs(report["rayleigh_ratio"] - v @ e @ v / (v @ v)))
    assert max(errors) < 1e-12
    return max(errors)


if __name__ == "__main__":
    error = check()
    classes = iter([screen.Bound, Decision])

    def create(n):
        cls = next(classes)
        return cls(n)

    with patch.object(screen, "Bound", create):
        result = screen.screen()
    result["check"] = error
    print(json.dumps(result, indent=2, allow_nan=False))
