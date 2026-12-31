"""Trace the eighth power using the shared Schur complement series."""

import json
from unittest.mock import patch

import numpy as np
import screen


class Series:
    def __init__(self, n):
        self.a = [None, None] + [np.zeros((n, n)) for _ in range(7)]
        self.local = 0.0

    def include(self, g, c):
        h = g @ g
        self.local += np.sum((h @ h) ** 2)
        cp = c
        for j in range(2, 9):
            self.a[j] += c.T @ cp
            if j != 8:
                cp = g @ cp

    def result(self, s):
        self.a[1] = s
        series = [np.eye(len(s))]
        for k in range(1, 8):
            item = self.a[k].copy()
            for j in range(1, k):
                item += self.a[j] @ series[k - j]
            series.append(item)
        trace = self.local + sum(j * np.sum(self.a[j] * series[8 - j].T) for j in range(1, 9))
        assert trace > 0
        return {"trace": trace, "bound": trace**0.125}


def check():
    x = np.arange(13 * 13).reshape(13, 13)
    a = np.cos(x + x.T)
    a[:4, 4:9] = a[4:9, :4] = 0.0
    m = Series(4)
    for b in [slice(4), slice(4, 9)]:
        m.include(a[b, b], a[b, 9:])
    ref = np.trace(np.linalg.matrix_power(a, 8))
    diff = abs(m.result(a[9:, 9:])["trace"] / ref - 1)
    assert diff <= 1e-12
    return diff


if __name__ == "__main__":
    error = check()
    classes = iter([screen.Bound, Series])

    def create(n):
        cls = next(classes)
        return cls(n)

    with patch.object(screen, "Bound", create):
        report = screen.screen()
    report["dense_error"] = error
    print(json.dumps(report, indent=2, allow_nan=False))
