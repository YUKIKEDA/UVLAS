"""Compare the numeric failure and local witnesses, excluding run-dependent metrics."""

import json
import sys
from pathlib import Path


def stable(report):
    for method in ["col", "scale", "mmd"]:
        row = report[method]
        if "error" in row:
            report[method] = {"error": row["error"], "order": row["order"]}
            continue
        row.pop("peak_kib")
        row.pop("seconds")
        assert row["condition_lower"] > 10**8 and row["known_error"] > 1e-6
        for name in ("known", "free"):
            assert row[name]["absolute"] > 1e-9 and row[name]["backward"] > 1e-9
    return report


for base in ("coupled", "tail"):
    name = f"{base}.json"
    assert stable(json.loads(Path(name).read_text())) == stable(
        json.loads((Path(sys.argv[1]) / name).read_text())
    )
