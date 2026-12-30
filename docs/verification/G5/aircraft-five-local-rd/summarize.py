"""Check panel counts and preserve all local and assembled diagnostics."""

import json
from pathlib import Path

from probe import WORK


def load(path):
    return json.loads(path.read_text())


def report(base):
    rank = load(Path("../aircraft-five-rank-rd") / f"{base}.json")
    panels = []
    for i in range(35 if base == "tail" else 80):
        row = {
            part: load(WORK / f"{base}.bin-{i}.{part}.json")
            for part in ("vol", "trace", "transfer")
        }
        assert row["vol"]["cols"] == (325 if i % 5 else 295)
        assert 0 <= row["transfer"]["index"] < row["trace"]["cols"]
        assert row["transfer"]["raw"] <= row["transfer"]["lower"]
        panels.append(row)
    assert sum(r["vol"]["cols"] for r in panels) + (4 if base == "coupled" else 0) == rank["local"]
    assert sum(r["trace"]["cols"] for r in panels) == rank["rank"]
    results = {}
    for part in ("vol", "trace"):
        cols = [r[part] for r in panels]
        condition = max(max(r["condition256"], r["condition448"]) for r in cols)
        error = max(max(r["error256"], r["error448"]) for r in cols)
        residual = max(r["gram"] for r in cols)
        results[part] = {
            "condition": condition,
            "projection": error,
            "gram": residual,
            "pass": condition <= 1e8 and error <= 1e-10 and residual <= 1e-9,
        }
    transfer = [r["transfer"] for r in panels]
    results["transfer"] = {
        "raw_fail": sum(r["raw"] > 10**8 for r in transfer),
        "fail": sum(r["lower"] > 10**8 for r in transfer),
        "min": min(r["lower"] for r in transfer),
        "max": max(r["lower"] for r in transfer),
        "direction_error": max(r["error_bound"] for r in transfer),
    }
    results["join"] = load(WORK / f"{base}-join.json")
    results["join"].pop("peak_kib")
    (WORK / f"{base}-details.json").write_text(json.dumps(panels, indent=2, allow_nan=False) + "\n")
    return results


if __name__ == "__main__":
    print(json.dumps({b: report(b) for b in ("tail", "coupled")}, indent=2, allow_nan=False))
