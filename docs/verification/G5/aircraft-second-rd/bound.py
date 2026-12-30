"""Compare ranks in support order and bound the remaining aircraft dimension."""

import csv
import json
import sys
from pathlib import Path


def read(work):
    def series(name, expected):
        with (work / f"{name}.csv").open() as file:
            rows = [tuple(map(int, row)) for row in csv.reader(file)]
        assert [i for i, _ in rows] == list(expected)
        return [n for _, n in rows]

    total = []
    for t, (count, width) in enumerate(((96, 6), (35, 5))):
        exact = series(f"local{t}-0", range(count))
        assert exact == series(f"local{t}-1", range(count))
        assert exact == [325 if j % width else 295 for j in range(count)]
        total.append(sum(exact))
    tail = series("1-0", range(35))
    assert tail == series("1-1", range(35))
    main = series("0-1", range(96))
    first = series("front", range(49))
    assert first == main[:49]
    assert first[:28] == series("0-0", range(28))
    ranks = [first[23]]
    shared = []
    for j in (3, 7, 11):
        local = series(f"window{j}", range(6 * j, 6 * j + 30))
        overlap = int((work / f"window{j}.overlap").read_text())
        assert 0 < overlap <= local[5]
        ranks.append(local[-1])
        shared.append(overlap)
    reach = sum(ranks) - sum(shared)
    assert reach >= main[-1]
    body = json.loads((work / "ribs.json").read_text())
    root = json.loads((work / "root.json").read_text())
    cut = 3 * (root["combined"] - root["root"] + 28)
    elements = {
        "beam": 16 * 6,
        "auxiliary": 3 * (128 * 98 - 16),
        "vertical": body["internal"],
        "tail": 3 * (total[1] - tail[-1]),
    }
    low = sum(elements.values()) + 3 * (total[0] - reach) - cut
    high = sum(elements.values()) + 3 * (total[0] - main[-1])
    return {
        "volume": total,
        "tail_rank": tail[-1],
        "windows": ranks,
        "overlap": shared,
        "rank_lower": main[-1],
        "rank_upper": reach,
        "root_upper": cut,
        "known": elements,
        "lower": low,
        "upper": high,
        "too_large": low > 105000,
    }


if __name__ == "__main__":
    result = read(Path(sys.argv[1]))
    print(json.dumps(result, indent=2))
    raise SystemExit(not result["too_large"])
