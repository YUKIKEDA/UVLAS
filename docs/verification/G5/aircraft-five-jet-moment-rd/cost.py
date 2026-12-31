"""Report total elapsed process times for internal and trace actions."""

import json

from interior import OUT

report = {}
for kind in ("inside", "mixed"):
    for part in (0, 1):
        runs = []
        for n in (16, 18):
            wall, rss = (OUT / f"{kind}{n}-{part}.time").read_text().split()
            runs.append([float(wall), int(rss)])
        report[f"{kind}-{part}"] = runs
print(json.dumps(report, indent=2))
