"""Compute actual file payloads separately from maximum process RSS."""

import json

from structure import OUT


def run():
    plan = json.loads((OUT / "layout.json").read_text())
    report = {}
    total = 0
    for rec in plan:
        row = rec["row"]
        seconds = float((OUT / f"{row}.log").read_text().split()[1])
        total += seconds
    report["sum_preparation_s"] = total
    for prefix in ("strip", "live", "chol"):
        report[prefix] = sum(
            path.stat().st_size
            for path in OUT.glob(prefix + "*.*")
            if path.suffix in {".bin", ".npy"}
        )
    for group, paths in (
        ("prepare", [str(i) for i in range(16)]),
        ("solve", ["solve"]),
        ("tail", ["tail"]),
        ("observe", [f"obs{i}" for i in range(4)]),
    ):
        pairs = [(OUT / f"{path}.time").read_text().split() for path in paths]
        report[group] = {
            "longest_s": max(float(p[0]) for p in pairs),
            "peak_kib": max(int(p[1]) for p in pairs),
        }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
