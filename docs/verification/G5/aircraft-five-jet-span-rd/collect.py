"""Combine the three independent studies and check the web cross terms."""

import json
import os
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import totals


class Inputs:
    def __truediv__(self, name):
        if name.startswith("mixed") and name.endswith("False.npz"):
            return Path(os.environ["JET_SPAN"]) / name
        if name.startswith("inside") and name.endswith("True.npz"):
            return Path(os.environ["JET_AXIS"]) / name
        return Path(os.environ["JET_MOMENT"]) / name


if __name__ == "__main__":
    record = StringIO()
    with patch.object(totals, "OUT", Inputs()), redirect_stdout(record):
        totals.run()
    results = json.loads(record.getvalue())
    web = results["web"]
    delta = max(abs(a["mass_H"] / 0.06688096670813981 - 1) for a in web["orders"])
    web["mass_error"] = delta
    web["passed"] = (
        web["passed"] and delta <= 1e-8 and max(*web["block_load"], *web["block_work"]) <= 1e-12
    )
    results["passed"] = results["passed"] and web["passed"]
    print(json.dumps(results, indent=2, allow_nan=False))
