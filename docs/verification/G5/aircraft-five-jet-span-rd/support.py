"""Locate the quadrature disagreement in the free internal coordinates."""

import json
import os
from pathlib import Path

import numpy as np
from interior import numbering
from root import ROOT

idx = next(iter(numbering().values()))[0]
report = {"switch": ROOT}
base = Path(os.environ["JET_SPAN"])
for key, folder in [
    ("width", Path(os.environ["JET_MOMENT"])),
    ("span", base),
    ("root", base / "root"),
]:
    a, b = [np.load(folder / f"mixed{n}-False.npz")["inner"].reshape(-1, 3) for n in (16, 18)]
    other = np.setdiff1d(np.arange(len(a)), idx)
    report[key] = {"all": np.linalg.norm(a - b), "outside": np.linalg.norm((a - b)[other])}
print(json.dumps(report, indent=2, allow_nan=False))
