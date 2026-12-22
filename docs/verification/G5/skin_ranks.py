"""Measure all 92 candidate 01 skins; keep failures in the output."""

import argparse
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from check_columns import stations


def measure(directory: Path, binary: Path, jobs: int) -> None:
    inputs = [s for s in stations(directory).splitlines() if s.startswith((b"main ", b"tail "))]
    if len(inputs) != 92 or len(set(inputs)) != 92:
        raise ValueError("expected 92 distinct skin records")

    def run(record: bytes) -> str:
        start = time.monotonic_ns()
        data = subprocess.check_output([binary, "--skin"], input=record).decode("ascii").strip()
        elapsed = time.monotonic_ns() - start
        name, i, _, j, _ = record.decode().split()
        fields = data.split(",")
        if len(fields) != 9 or fields[:4] != [name, i, j, "246"]:
            raise ValueError(f"unexpected result for {record!r}")
        return f"{data},{elapsed}"

    print("patch,i,j,raw_scalar,with_anchor_scalar,local_rank,digits,prime,actions,elapsed_ns")
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for line in pool.map(run, inputs):
            print(line, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--jobs", type=int, choices=range(1, 5), default=1)
    args = parser.parse_args()
    measure(args.directory, args.binary.resolve(), args.jobs)
