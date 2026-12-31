"""Report changes with quadrature while keeping every trial direction fixed."""

import json
import sys
from pathlib import Path

import numpy as np


def read(p):
    return json.loads(p.read_text())


def scan(folder, name):
    data = {}
    for n in (16, 18):
        root = folder / str(n)
        rows = (
            read(root / "rear.jsonl")["rows"]
            if name == "rear"
            else [
                json.loads(line)
                for start in (0, 8)
                for line in (root / f"main{start}.jsonl").read_text().splitlines()
            ]
        )
        assert [row["row"] for row in rows] == list(range(7 if name == "rear" else 16))
        data[str(n)] = {
            "private": rows,
            "shared": read(root / f"{name}-rank.json"),
            "cosine": sum(row["work"] for row in rows),
        }
    for old in (8, 16):
        report = {
            "coordinates": read(folder / "16" / f"{name}-coordinates.json")
            if old == 16
            else read(Path(f"{name}-coordinates.json"))
        }
        entries = []
        for n in (8, 16, 18) if old == 8 else (16, 18):
            src = folder / f"o{old}-{n}"
            at = read(src / f"{name}.json")
            report[f"order{n}"] = at
            entries.append(np.load(src / f"{name}-action.npy"))
        samples = [np.array(report[f"order{k}"]["direct"]) for k in (16, 18)]
        report["work_difference"] = float(np.max(abs(samples[0] - samples[1])))
        report["action_difference"] = np.linalg.norm(entries[-1] - entries[-2], axis=0).tolist()
        data[f"from{old}"] = report
    return data


if __name__ == "__main__":
    print(json.dumps(scan(Path(sys.argv[1]), sys.argv[2]), indent=2, allow_nan=False))
