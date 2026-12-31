"""Unpack one record per original trial."""

import json
import os
from pathlib import Path

folder = Path(os.environ["JET_DUAL"])
records = [json.loads(line) for line in (folder / "check.jsonl").read_text().splitlines()]
assert len(records) == 4
(folder / "result.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
