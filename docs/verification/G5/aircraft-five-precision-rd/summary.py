"""Separate quadrature, coefficient and arithmetic effects using the same direction."""

import json
import os
from pathlib import Path

import numpy as np

OUT = Path(os.environ["PRECISE"])


def report():
    rows = {}
    actions = {}
    for n in [16, 18]:
        for kind in ("double", "extended", "double-stored", "extended-stored"):
            key = f"{n}-{kind}"
            rows[key] = json.loads((OUT / f"{key}.json").read_text())
            actions[key] = np.load(OUT / f"{key}.npy")
            assert rows[key]["bits"] == (64 if kind.startswith("extended") else 53)
            assert actions[key].shape == (1142,)

    def distance(x, y):
        return float(np.linalg.norm(actions[x] - actions[y]))

    return {
        "measurements": rows,
        "order": {
            kind: distance("16-" + kind, "18-" + kind)
            for kind in ("double", "extended", "double-stored", "extended-stored")
        },
        "precision": {
            str(n) + suffix: distance(f"{n}-double{suffix}", f"{n}-extended{suffix}")
            for suffix in ("", "-stored")
            for n in (16, 18)
        },
        "coefficients": {
            k: distance(k, k + "-stored") for k in actions if not k.endswith("-stored")
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
