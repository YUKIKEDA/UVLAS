"""Test the dimension bounds against the newly issued generation inputs."""

import csv
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import perf_inputs_v2 as v2


def sequence(root, name, size):
    with (root / f"{name}.csv").open() as f:
        rows = [tuple(map(int, r)) for r in csv.reader(f)]
    assert [i for i, _ in rows] == list(range(size))
    return [k for _, k in rows]


def check(work):
    parent = Path(v2.__file__).parent
    with TemporaryDirectory() as tmp:
        dest = Path(tmp) / "generated"
        v2.generate(dest)
        assert (dest / "digests.json").read_bytes() == (parent / "digests-v2.json").read_bytes()
        old, trial, prior = json.loads((dest / "input.json").read_text())["candidates"][:3]
        assert old["span_chord"] == [16, 4] and prior["span_chord"] == [16, 6]
        assert trial["span_chord"] == [16, 5] and trial["beam_segments"] == 16
        assert trial["patches"] == {
            "main": [16, 5],
            "tail": [7, 5],
            "web": [17, 1],
            "rib1": [8, 1],
            "rib2": [7, 1],
            "rib3": [6, 1],
        }
        assert trial["patches"]["tail"] == prior["patches"]["tail"]
        patch_hash = v2.digest(dest / "patches-02.json")
    volume = sequence(work, "volume0", 80)
    assert volume == sequence(work, "volume1", 80) == [295, 325, 325, 325, 325] * 16
    modular = sequence(work, "modular", 80)[-1]
    parts = []
    for j in range(0, 80, 20):
        start, rank = map(int, (work / f"part{j}.csv").read_text().split(","))
        assert j == start and rank > 0
        parts.append(rank)
    assert modular <= sum(parts) <= sum(volume)
    old = Path("../aircraft-second-rd")
    tail = sequence(old, "local1-0", 35)
    fixed = sequence(old, "1-0", 35)
    assert tail == sequence(old, "local1-1", 35) and fixed == sequence(old, "1-1", 35)
    rib = json.loads((work / "ribs.json").read_text())
    assert rib["panels"] == 44
    components = {
        "beam": 16 * 6,
        "auxiliary": 3 * (128 * 98 - 16),
        "vertical": rib["internal"],
        "tail": 3 * (sum(tail) - fixed[-1]),
    }
    cut = 3 * (volume[3] + 28)
    low = sum(components.values()) + 3 * (sum(volume) - sum(parts)) - cut
    high = sum(components.values()) + 3 * (sum(volume) - modular)
    first = json.loads(Path("../aircraft-count-rd/count.json").read_text())["total"]
    assert first < 95000
    assert all(v2.select(iter([(16, 4, first), (16, 5, n)])) == (16, 5) for n in (low, high))
    return {
        "generator": v2.digest(Path(v2.__file__)),
        "patch_hash": patch_hash,
        "first": first,
        "trial": trial,
        "main": sum(volume),
        "rank_lower": modular,
        "parts": parts,
        "rank_upper": sum(parts),
        "components": components,
        "root_upper": cut,
        "lower": low,
        "upper": high,
        "in_range": 95000 <= low <= high <= 105000,
    }


if __name__ == "__main__":
    print(json.dumps(check(Path(sys.argv[1])), indent=2))
