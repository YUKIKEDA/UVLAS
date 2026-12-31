"""Run the fixed local jet comparison on all panels or collate all results."""

import json
import sys
from pathlib import Path

from jets import run

FOLDER = Path(sys.argv[3])


def check(start):
    results = []
    times = []
    for row in range(start, 16, 4):
        for p in range(5):
            result, timing = run(row, p)
            results.append(result)
            times.append(timing)
            print(row, p, result["passed"], flush=True)
    for key, records in [("result", results), ("timing", times)]:
        (FOLDER / f"{key}{start}.json").write_text(json.dumps(records, allow_nan=False, indent=2))


def summarize():
    panels = sorted(
        [row for i in range(4) for row in json.loads((FOLDER / f"result{i}.json").read_text())],
        key=lambda x: (x["strip"], x["panel"]),
    )
    assert len(panels) == 80 and all(
        (p["strip"], p["panel"]) == divmod(i, 5) for i, p in enumerate(panels)
    )
    assert panels[6] == json.loads(Path("panel.json").read_text())
    previous = json.loads(Path("../aircraft-five-closure-rd/dimensions.json").read_text())
    for i, n in enumerate(("16", "18")):
        assert sum(p["points"][i] for p in panels) == previous[n]["points"]
    return {"passed": sum(p["passed"] for p in panels), "panels": panels}


if __name__ == "__main__":
    if sys.argv[1] == "combine":
        print(json.dumps(summarize(), indent=2, allow_nan=False))
    else:
        check(int(sys.argv[1]))
