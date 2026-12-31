"""Retain strip-level action errors and single-process resource measurements."""

import json

from wing_blocks import OUT

rows = []
for row in range(16):
    i, size, count, relative, seconds = (OUT / f"{row}.log").read_text().split()
    elapsed, rss = (OUT / f"{row}.time").read_text().split()
    assert int(i) == row
    rows.append(
        {
            "row": row,
            "size": int(size),
            "points": int(count),
            "relative": float(relative),
            "assembly_check_s": float(seconds),
            "elapsed_s": float(elapsed),
            "peak_kib": int(rss),
        }
    )
print(json.dumps(rows, indent=2, allow_nan=False))
