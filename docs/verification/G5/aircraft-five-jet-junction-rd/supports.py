"""Map the unprojected boundary terms to strips and count shared columns."""

import json
from collections import Counter

import numpy as np
from junction import OUT
from wing_blocks import layout


def chart(d):
    ids = d["ids"]
    skin = ids[ids >= 12576]
    row = (skin[0] - 12576) // 1595
    assert np.all((skin - 12576) // 1595 == row)
    return int(row)


def inspect_groups():
    areas = []
    storage = 0
    for i in range(4):
        for line in (OUT / f"{i}.log").read_text().splitlines():
            row, points, count, size, seconds = line.split()
            names = sorted(OUT.glob(f"{row}-*.npz"))
            assert len(names) == int(count)
            members = Counter()
            for path in names:
                with np.load(path) as d:
                    r = chart(d)
                    nodes, idx = layout(r)
                    extra = np.setdiff1d(d["beam"], idx)
                    members[r, len(extra)] += 1
                    assert np.all(np.isin(d["ids"][d["ids"] < 12576], nodes))
            areas.append(
                {
                    "row": int(row),
                    "points": int(points),
                    "seconds": float(seconds),
                    "groups": [[k, m, n] for (k, m), n in sorted(members.items())],
                }
            )
            storage += int(size)
    assert len(areas) == 44
    print(
        json.dumps(
            {"storage": storage, "rows": sorted(areas, key=lambda v: v["row"])},
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    inspect_groups()
