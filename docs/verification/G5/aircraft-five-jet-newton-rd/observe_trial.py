"""Observe all trial displacements at the same physical tail surface points."""

import json

import numpy as np
from linear_observations import aft
from pressure import LOAD
from tangent import OUT


def observe():
    history = json.loads((OUT / "history.json").read_text())
    accepted = [i for i, r in enumerate(history) if "alpha" in r]
    state = np.zeros((98937, 1 + len(accepted)))
    state[:, 0] = np.load(LOAD / "solution.npz")["q"][:, 4]
    for i in accepted:
        state[84051:, i + 1] = np.load(OUT / f"trial{i}.npy")
    norms = np.zeros(state.shape[1])
    change = norms[1:].copy()
    count = 0
    for values in aft(state):
        norms = np.maximum(norms, np.linalg.norm(values, axis=1).max(axis=0))
        change = np.maximum(change, np.linalg.norm(np.diff(values, axis=2), axis=1).max(axis=0))
        count += len(values)
    assert count == 143360
    print(
        json.dumps({"max_m": norms.tolist(), "delta_m": change.tolist()}, indent=2, allow_nan=False)
    )


if __name__ == "__main__":
    observe()
