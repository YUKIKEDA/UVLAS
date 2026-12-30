"""Verify totals and summarize forward and reverse strip trials."""

import json
import sys
from pathlib import Path


def report(folder, base):
    def load(name):
        return json.loads((folder / name).read_text())

    ranks = load(f"{base}.json")
    bands = ranks["bands"]
    assert len(bands) == (16 if base == "coupled" else 7)
    assert all(b["inside"] + b["both_rank"] + b["internal_rank"] == 1595 for b in bands)
    assert sum(b["both_rank"] for b in bands) - ranks["edge_rank"] == ranks["shared"]
    assert sum(b["inside"] for b in bands) == ranks["inside"]
    assert (
        ranks["shared"] + ranks["inside"] == ranks["total"] == (8050 if base == "coupled" else 4962)
    )
    result = {"rank": ranks}
    for suffix in ("json", "weak"):
        rows = [load(f"{base}-{i}.{suffix}") for i in range(len(bands))]
        peak = {
            name: max(row[side][name] for row in rows for side in ("forward", "reverse"))
            for name in ("residual", "gram")
        }
        angles = [max(row["inside"], row["boundary"]) for row in rows]
        bad = [i for i, angle in enumerate(angles) if angle > 1e-6]
        result[suffix] = {
            **peak,
            "angle": max(angles),
            "bad": bad,
            "pass": not bad and max(peak.values()) <= 1e-9,
            "rows": rows,
        }
    return result


if __name__ == "__main__":
    work = Path(sys.argv[1])
    for name in ["coupled", "tail"]:
        data = report(work, name)
        (work / f"{name}-result.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n"
        )
        print(name, data["rank"]["total"])
        for key in ["json", "weak"]:
            print(key, {k: v for k, v in data[key].items() if k != "rows"})
