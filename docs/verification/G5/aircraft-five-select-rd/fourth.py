"""Tighten an inconclusive Frobenius bound on the same projected subspace."""

import json
from unittest.mock import patch

import numpy as np
import screen


class Fourth:
    def __init__(self, n):
        self.p = np.zeros((n, n))
        self.w = np.zeros_like(self.p)
        self.total = 0.0

    def include(self, g, c):
        gc = g @ c
        self.p += c.T @ c
        self.w += c.T @ gc
        self.total += np.sum((g @ g) ** 2) + 4 * np.sum(gc**2)

    def result(self, s):
        sq = s @ s
        trace = (
            self.total
            + 2 * np.sum(self.p**2)
            + 4 * np.sum(self.w * s.T)
            + 4 * np.sum(self.p * sq.T)
            + np.sum(sq**2)
        )
        return trace**0.25


def check():
    x = np.arange(13 * 13, dtype=float).reshape(13, 13)
    a = np.cos(x + x.T)
    a[:4, 4:9] = a[4:9, :4] = 0.0
    m = Fourth(4)
    for b in [slice(4), slice(4, 9)]:
        m.include(a[b, b], a[b, 9:])
    value = m.result(a[9:, 9:])
    ref = np.sqrt(np.linalg.norm(a @ a))
    assert abs(value - ref) < 1e-12
    return abs(value - ref)


if __name__ == "__main__":
    with patch.object(screen, "Bound", Fourth):
        report = screen.screen()
    report["dense_error"] = check()
    print(json.dumps(report, indent=2, allow_nan=False))
