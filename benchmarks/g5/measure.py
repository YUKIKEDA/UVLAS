"""Run the four Linux G5 process probes on separate logical CPUs."""

import argparse
import os
import subprocess
import time
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve(strict=True)
    output = args.output
    output.mkdir()
    processes = {}
    ticks = os.sysconf("SC_CLK_TCK")
    with (output / "rss.csv").open("w", encoding="ascii") as rss:
        print("mode,elapsed_s,rss_kib", file=rss)
        for cpu, mode in [(2, "dense"), (4, "material"), (6, "station"), (8, "edge")]:
            with (output / f"{mode}.csv").open("w", encoding="ascii") as trace:
                processes[mode] = subprocess.Popen(
                    ["taskset", "-c", str(cpu), str(binary), mode],
                    stdout=trace,
                    stderr=subprocess.STDOUT,
                )
        while any(p.poll() is None for p in processes.values()):
            for mode, process in processes.items():
                if process.poll() is not None:
                    continue
                source = Path(f"/proc/{process.pid}")
                try:
                    start = int((source / "stat").read_text().rsplit(")", 1)[1].split()[19])
                    now = float(Path("/proc/uptime").read_text().split()[0])
                    for line in (source / "status").read_text().splitlines():
                        if line.startswith("VmRSS:"):
                            print(f"{mode},{now - start / ticks:.2f},{line.split()[1]}", file=rss)
                except (FileNotFoundError, ProcessLookupError):
                    continue
            rss.flush()
            time.sleep(1)
    for mode, process in processes.items():
        if process.wait() != 0:
            raise SystemExit(f"{mode} failed; inspect {output}/{mode}.csv")


if __name__ == "__main__":
    main()
