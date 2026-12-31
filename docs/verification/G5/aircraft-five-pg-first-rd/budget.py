"""Count symmetric strip membership and LU storage after shared PG projection."""

import json
import os
from pathlib import Path

from storage import layout, strips

DIR = Path(os.environ["PGFIRST"])


def read(path):
    return json.loads(Path(path).read_text())


def count():
    base = read("../aircraft-five-storage-rd/ranges.json")
    prep = read(DIR / "prepare.json")
    aft = read("../aircraft-five-skin-recovery-rd/rear-orders.json")["16"]["shared"]
    web = 17301664
    extras = aft["local_bytes"] + aft["extra_bytes"] + web + prep["private_bytes"]
    main, tail = strips()
    entries = layout(main)["entries"] + layout(tail)["entries"]
    assert entries == base["entries"][0]
    rows = []
    for kind in ("separate", "global"):
        if kind == "global":
            for i in range(15):
                main[i, i + 1] -= 3 * 97
                main[0, 15] += 3 * 97
                assert main[i, i + 1] > 0
            # Unchanged support groups imply the same number of interval pairs.
        n = layout(main)["entries"] + layout(tail)["entries"]
        values = 8 * (4 * n + main.total() + tail.total())
        additional = extras + prep[kind + "_bytes"]
        partial = base["indices"]
        total = values + sum(partial.values()) + base["lift"] + additional
        rows.append(
            {
                "kind": kind,
                "entries": n,
                "values": values,
                "added_transforms": additional,
                "subtotal": total,
                "left48": 48 * 2**30 - total,
            }
        )
    return rows


if __name__ == "__main__":
    print(json.dumps(count(), indent=2, allow_nan=False))
