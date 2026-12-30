"""Count coordinates only after checking both rank and null-space certificates."""

import csv
import json
import sys
from pathlib import Path

import mesh
import perf_inputs
from mapped import numbering


def load(name):
    return json.loads(Path(name).read_text())


def run(work):
    def sequence(j):
        with (work / f"rank{j}.csv").open() as file:
            return [tuple(map(int, row)) for row in csv.reader(file)]

    integer = sequence(0)
    assert integer == sequence(1) and [i for i, _ in integer] == list(range(28))
    with Path("../skin-ranks-recovered-linux.csv").open() as file:
        local = {
            (int(row["i"]), int(row["j"])): int(row["local_rank"])
            for row in csv.DictReader(file)
            if row["patch"] == "tail"
        }
    assert local == {(i, j): 325 if j else 295 for i in range(7) for j in range(4)}
    table = load(work / "kernel.json")
    assert table["local"] == sum(local.values()) and table["rank"] == integer[-1][1]
    k = table["free"]
    n = table["local"]
    assert k + table["rank"] == n
    main = load("../wing-total-action-rd/result.json")
    assert main["verified"] and main["detected"]
    d = main["count"] + 3 * k
    pg = load("../spar-shared-trace-rd/modular.json")["results"][0]["orthogonal"]
    root = load("../wing-root-action-rd/transform.json")
    assert pg["verified"] and root["passed"]
    pieces = {
        "main_pg": pg["bytes"],
        "root": root["forward"]["bytes"],
        "auxiliary": mesh.SKIN.nbytes,
        "vertical": sum(x.nbytes for x in numbering().values()),
    }
    assert perf_inputs.divisions(16, 4)["tail"] == (7, 4)
    return {
        "main": main["count"],
        "tail": 3 * k,
        "total": d,
        "eligible": 95000 <= d <= 105000,
        "pieces": pieces,
        "main_bytes": sum(pieces.values()),
        "tail_dense": 8 * n * k,
        "tail_csr": 16 * table["active"] + 8 * (table["rank"] + 1 + n),
        "total_dense": sum(pieces.values()) + 8 * n * k,
        "vector": 8 * d,
        "square": 8 * d * d,
        "next": perf_inputs.divisions(*perf_inputs.SERIES[1]) if d < 95000 or d > 105000 else None,
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
