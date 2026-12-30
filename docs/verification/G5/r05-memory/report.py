"""Cross-check 18 public runs against the uninstrumented outputs and retain stage totals."""

import csv
import sys
from pathlib import Path


def read(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def summarize(work, dest):
    baseline = read(Path(__file__).resolve().parents[1] / "r05-solve-linux.csv")
    measured = read(work / "timing.csv")
    if len(measured) != 18 or len(baseline) != 18:
        raise ValueError("incomplete diagnostic")
    results = []
    traces = {}
    for row, expected in zip(measured, baseline, strict=True):
        if any(row[k] != v for k, v in expected.items() if k not in {"wall_ns", "max_rss_kib"}):
            raise ValueError("solution changed")
        route = row["input"]
        prefix = [row["run"], route, row["api"]]
        folder = work / "-".join(prefix)
        memory = (folder / "memory.csv").read_bytes()
        terms = (folder / "terms.csv").read_bytes()
        if traces.setdefault(route, memory) != memory or traces.setdefault("terms", terms) != terms:
            raise ValueError("nonrepeatable accounting")
        stages = list(csv.reader(memory.decode().splitlines()))
        for phase in ("begin", "assembled", "llt", "accepted"):
            if sum(x[0] == phase for x in stages) != int(row["iterations"]):
                raise ValueError("incomplete Newton trace")
        for i in (1, 2, 3, 4):
            values = [int(x[i]) for x in stages]
            if values != sorted(values):
                raise ValueError("nonmonotonic meter")
        by_name = {x[0]: x for x in stages}
        rank = int(by_name["rank"][2]) - int(by_name["dictionary"][2])
        results.append(
            [
                *prefix,
                by_name["read"][2],
                rank,
                by_name["prepare"][2],
                by_name["solve"][2],
                *by_name["return"][2:5],
                row["comparison_sha256"],
            ]
        )
    dest.mkdir()
    with (dest / "runs.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "run",
                "input",
                "api",
                "read_B",
                "rank_only_B",
                "prepared_B",
                "solved_B",
                "published_B",
                "max_external_B",
                "max_forecast_B",
                "comparison_sha256",
            ]
        )
        writer.writerows(results)
    for key, data in traces.items():
        header = (
            b"entries,width_B,external_B,source,line\n"
            if key == "terms"
            else b"phase,calls,owned_B,max_external_B,max_forecast_B,external_source,line\n"
        )
        (dest / f"{key}.csv").write_bytes(header + data)


if __name__ == "__main__":
    summarize(Path(sys.argv[1]), Path(sys.argv[2]))
