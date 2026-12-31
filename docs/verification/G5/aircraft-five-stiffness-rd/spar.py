"""Check the 96 front spar loads and tangent products in shared coordinates."""

import os
from pathlib import Path
from unittest.mock import patch

import action
import nodal
from capture import beam
from elastic import SOURCE, save

with patch.object(nodal, "case", beam):
    report, columns = nodal.assess(SOURCE, Path(os.environ["ASSEMBLY"]) / "nodal")
assert report["passed"]
passed = save(
    "spar",
    action.states()[:96, 0],
    columns[:, :2],
    report["direct"][1:3],
    None,
    nodal_ratio=report["nodal_error"][:2],
)
raise SystemExit(not passed)
