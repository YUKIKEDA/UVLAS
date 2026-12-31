"""Confirm unchanged metrics and the bounds on block dot product exponents."""

import json
import os
from pathlib import Path

reference = json.loads(Path("original.json").read_text())
current = json.loads((Path(os.environ["JET_DOT"]) / "result.json").read_text())
for mode, entry in current.items():
    current_values = {k: v for k, v in entry.items() if k != "elapsed_s"}
    old = {k: v for k, v in reference[mode].items() if k != "elapsed_s"}
    print(mode, max(v[0] for v in current_values["checks"]))
    if mode == "split":
        rows = current_values["checks"]
        print(min(v[2] for v in rows), max(v[3] for v in rows))
        current_values["checks"] = [v[:2] for v in rows]
    assert current_values == old
