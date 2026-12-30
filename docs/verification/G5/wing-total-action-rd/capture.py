"""Recompute and retain the skin and beam vectors just before projection."""

import sys
from pathlib import Path
from unittest.mock import patch

import action
import numpy as np
import wing

if __name__ == "__main__":
    work, out, casepath, exe = map(Path, sys.argv[1:])
    project = action.projected
    pieces = []

    def gather(q, y, e, w):
        pieces.append(
            (
                q[:, :3].sum(axis=1),
                np.column_stack((y[:, 6], y[:, 3:6].sum(axis=1), y[:, :3].sum(axis=1))),
            )
        )
        return project(q, y, e, w)

    with patch.object(action, "projected", gather):
        result = wing.run(work, out, casepath, exe)
    assert result["verified"] and len(pieces) == 2
    u, vectors = pieces[-1]
    np.savez(out / "main.npz", u=u, vectors=vectors, kg=result["combined_kg"])
