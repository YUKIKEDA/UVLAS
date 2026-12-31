"""Summarize all line candidates, independently of their elapsed times."""

import json
import os
from pathlib import Path

base = Path(os.environ["JET_CUBIC"])
rows = [json.loads(line) for line in (base / "check.jsonl").read_text().splitlines()]
assert len(rows) == 4
for row in rows:
    assert row["direct"] == row["cubic"] == row["original"]
    assert row["min_det"] > 0 and row["min_orientation"] > 0
    assert row["errors"][-1][0] == row["original"]
    print(
        row["cubic_s"],
        row["direct_s"],
        [max(column) for column in zip(*row["errors"], strict=True)],
    )
    del row["cubic_s"], row["direct_s"]
(base / "result.json").write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
