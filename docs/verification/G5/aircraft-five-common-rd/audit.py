"""Verify exact space agreement, dimensions and the two global lifting checks."""

import hashlib
import json
import sys
from pathlib import Path

from interface import read
from reduce_strip import rank


def load(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def collect(folder, base, n):
    sparse = folder / "sparse" / base
    original = folder / base
    result = []
    for i in range(n):
        idx, chord, combined, kept, bits = load(sparse / f"{i}.json")
        assert i == idx
        path = sparse / f"{i}.basis"
        rows = read(path)
        assert len(rows) == kept
        col = {
            "strip": i,
            "internal_rank": chord,
            "with_endpoints": combined,
            "count": kept,
            "bits": bits,
            "sha256": digest(path),
        }
        direct = original / f"{i}.basis"
        if i < 8:
            raw = read(direct)
            col["direct"] = digest(direct)
            col["union_rank"] = rank(rows + raw)
            assert len(raw) == col["union_rank"] == kept
        col["maps"] = [load(original / f"{i}-{o}.json") for o in (0, 1)]
        result.append(col)
    both = [load(sparse / f"support{o}.json") for o in (0, 1)]
    for rec in both:
        assert rec["rank"] == (754 if n == 16 else 468)
        assert len(rec["spans"]) == 3 * n - 3
    return {"strips": result, "directions": both}


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    root = Path(sys.argv[1])
    for name, n in [("coupled", 16), ("tail", 7)]:
        output = collect(root, name, n)
        (root / f"{name}-inputs.json").write_text(
            json.dumps(output, indent=2, allow_nan=False) + "\n"
        )
        print(name, max(rec["condition"] for panel in output["strips"] for rec in panel["maps"]))
        for item in output["directions"][:1]:
            for size in (1, 2, 3):
                print(
                    size,
                    sorted({r[2] for r in item["spans"] if r[1] == size}),
                    sum(r[3] for r in item["spans"] if r[1] == size),
                )
