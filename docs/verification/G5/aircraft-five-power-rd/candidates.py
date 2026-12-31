"""Collect only the selected columns of the symmetric strip operator."""

import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import screen
from factor import OUT

DEST = Path(os.environ["POWER"])


class Record:
    def __init__(self, n):
        self.n = n
        self.x = 0
        self.y = 0
        self.basis = np.zeros((20509, 302))
        self.defect = np.zeros_like(self.basis)
        self.v = None
        self.u = None

    def choose(self, tri):
        selected = choose(tri)
        if self.v is None:
            self.v = selected
            self.basis[-self.n :, -67:] = selected
        else:
            self.u = selected
        return selected

    def include(self, g, c):
        i = slice(self.x, self.x + len(g))
        j = slice(self.y, self.y + self.u.shape[1])
        self.basis[i, j] = self.u
        self.defect[i, j] = g @ self.u
        self.defect[-self.n :, j] = c.T @ self.u
        self.defect[i, -67:] = c @ self.v
        self.x = i.stop
        self.y = j.stop

    def result(self, s):
        assert self.x + self.n == 20509 and self.y == 235
        self.defect[-self.n :, -67:] = s @ self.v
        np.savez(DEST / f"selected{OUT.name}.npz", basis=self.basis, defect=self.defect)


if __name__ == "__main__":
    chosen = Record(2624)
    choose = screen.select
    builders = iter((chosen, screen.Bound(2624)))

    def make(n):
        assert n == 2624
        return next(builders)

    with patch.object(screen, "select", chosen.choose), patch.object(screen, "Bound", make):
        screen.screen()
