"""Summarize V05. With --import-dir, verify outputs before printing source CSV."""

import argparse
import csv
import json
import sys
from decimal import Decimal
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
CPUS = {
    "axial": (5, 6, 7),
    "caxial": (1, 1, 1),
    "bending": (9, 10, 11),
    "cbend": (1, 1, 1),
    "steady": (1, 1, 1),
    "julia": (2, 2, 2),
    "harmonic": (1, 1, 1),
    "sharpy": (3, 3, 3),
}
HEADER = [
    "job",
    "trial",
    "cpu",
    "elapsed_s",
    "user_s",
    "system_s",
    "max_rss_KiB",
    "exit_code",
    "checked",
]


def verify(job: str, run: Path, data: Path) -> None:
    def compare(actual: bytes, reference: bytes) -> None:
        if not reference or actual != reference:
            raise ValueError(f"output mismatch: {run}")

    steady = data / "IM-03/steady-vortexlattice"
    heave = data / "IM-03/sharpy-heave"
    axial = data / "IM-02/chrono-axial"
    bend = data / "IM-02/chrono-bending"
    if job in ("axial", "bending"):
        source, result = (
            (axial / "input", axial / "source")
            if job == "axial"
            else (bend, bend / "results")
        )
        for name in ("case.json", "observations.json", "requirements.json"):
            compare((run / name).read_bytes(), (source / name).read_bytes())
        status = json.loads((run / "results/status.json").read_bytes())
        if status["completed"] is not True or status["exit_code"] != 0:
            raise ValueError(f"incomplete solve: {run}")
        compare(
            (run / "results/observations.csv").read_text().encode(),
            (result / "observations.csv").read_text().encode(),
        )
    elif job in ("caxial", "cbend"):
        ref = axial / "nominal.json" if job == "caxial" else bend / "n4.json"
        ignored = {"seconds_model_and_solve", "seconds_solve", "solve", "model_solve"}

        def values(path: Path) -> dict:
            return {
                k: v
                for k, v in json.loads(path.read_bytes()).items()
                if k not in ignored
            }

        if not values(ref) or values(run / "output.json") != values(ref):
            raise ValueError(f"Chrono mismatch: {run}")
    elif job in ("steady", "harmonic"):
        ref = steady / "uvlas.log" if job == "steady" else heave / "product.txt"
        prefix = b"A12," if job == "steady" else b"A14 "

        def lines(path: Path) -> bytes:
            return b"".join(
                line
                for line in path.read_bytes().splitlines(True)
                if line.startswith(prefix)
            )

        compare(lines(run / "run.log"), lines(ref))
    elif job == "julia":
        for name in ("vl.csv", "vl_geometry.csv"):
            compare((run / name).read_bytes(), (steady / name).read_bytes())
    elif job == "sharpy":
        compare(
            (run / "history.csv").read_bytes(), (heave / "history.csv").read_bytes()
        )


def summarize(rows: list[list[str]], export: bool) -> None:
    expected = [
        (job, str(i), str(cpu))
        for job, cpus in CPUS.items()
        for i, cpu in enumerate(cpus, 1)
    ]
    if [tuple(row[:3]) for row in rows] != expected:
        raise ValueError(
            "expected exactly three ordered trials per job with the recorded CPU affinities"
        )
    groups = {}
    for job, trial, _, wall, user, system, rss, code, checked in rows:
        numbers = [Decimal(v) for v in (wall, user, system)]
        if (code, checked) != ("0", "verified") or not all(
            v.is_finite() and v >= 0 for v in numbers
        ):
            raise ValueError(f"failed or invalid trial: {job}{trial}")
        if not numbers[0] or int(rss) <= 0:
            raise ValueError(f"invalid elapsed time or RSS: {job}{trial}")
        groups.setdefault(job, []).append(
            (numbers[0], numbers[1] + numbers[2], int(rss))
        )
    if export:
        csv.writer(sys.stdout, lineterminator="\n").writerows([HEADER, *rows])
        return
    for job, samples in groups.items():
        cells = [f"{median(col)} ({min(col)}〜{max(col)})" for col in zip(*samples)]
        print("|", job, "|", " | ".join(cells), "|")
    product = {"axial", "bending", "steady", "harmonic"}
    for label, jobs in (
        ("UVLAS", product),
        ("external", groups.keys() - product),
        ("all", groups.keys()),
        ("plate", ("axial", "bending")),
    ):
        duration = sum(sample[0] for job in jobs for sample in groups[job])
        print(f"{label}: {duration} process-s")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--import-dir", type=Path)
    parser.add_argument("--verification", type=Path, default=HERE.parent)
    parser.add_argument("--csv", type=Path, default=HERE / "timing.csv")
    args = parser.parse_args()
    if args.import_dir:
        rows = []
        for job, cpus in CPUS.items():
            for i, cpu in enumerate(cpus, 1):
                run = args.import_dir / f"{job}{i}"
                verify(job, run, args.verification)
                with (run / "timing.csv").open(newline="") as source:
                    (record,) = csv.reader(source)
                rows.append(
                    [
                        job,
                        str(i),
                        str(cpu),
                        *record,
                        (run / "checked").read_text().strip(),
                    ]
                )
        summarize(rows, True)
    else:
        with args.csv.open(newline="") as source:
            reader = csv.reader(source)
            if next(reader) != HEADER:
                raise ValueError("invalid timing.csv header")
            summarize(list(reader), False)


if __name__ == "__main__":
    main()
