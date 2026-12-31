"""Apply the same bounded correction at 1/16 to the quadratic predictor."""

import json
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import solve_trial
import stages
from follow import LOAD, settle

OUT = Path(os.environ["JET_CURVE"])


class Serial:
    map = staticmethod(map)


def run():
    g = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    guess = np.load(OUT / "second.npy")
    trial = {"parent": 4, "end": 8}
    with patch.object(stages, "OUT", OUT), patch.object(solve_trial, "OUT", OUT):
        trial["status"], accepted = settle(Serial(), g, guess, trial)
    if accepted is not None:
        np.save(OUT / "solution.npy", accepted[0])
    (OUT / "correct.json").write_text(json.dumps(trial, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    run()
