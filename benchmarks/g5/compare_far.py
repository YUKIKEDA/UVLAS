"""Compare three alternating station evaluations at one logical CPU on Linux."""

import argparse
import hashlib
import os
import subprocess
from contextlib import ExitStack
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpu", type=int, default=6)
    args = parser.parse_args()
    args.output.mkdir()
    with ExitStack() as stack:
        tests = []
        for label, binary, cpu in (
            ("before", args.reference, args.cpu),
            ("after", args.candidate, args.cpu + 1),
        ):
            fields = stack.enter_context((args.output / f"{label}.fields").open("wb"))
            log = stack.enter_context((args.output / f"{label}.csv").open("w", encoding="ascii"))
            proc = stack.enter_context(
                subprocess.Popen(
                    ["taskset", "-c", str(cpu), binary.resolve(strict=True), "station-repeat"],
                    stdin=subprocess.PIPE,
                    stdout=subprocess.PIPE,
                    stderr=fields,
                    text=True,
                    encoding="ascii",
                )
            )
            stack.callback(proc.kill)
            tests.append((proc, log, fields))

        def read(proc, log, marker):
            for line in proc.stdout:
                print(line, file=log, end="", flush=True)
                if line.rstrip() == marker:
                    return
            raise RuntimeError(f"missing {marker} from {proc.args}")

        for proc, log, _ in tests:
            read(proc, log, "ready,0")
            os.sched_setaffinity(proc.pid, {args.cpu})
        expected = None
        for trial in range(3):
            for proc, log, fields in tests:
                start = fields.tell()
                print("run", file=proc.stdin, flush=True)
                read(proc, log, "done" if trial == 2 else f"ready,{trial + 1}")
                with Path(fields.name).open("rb") as source:
                    source.seek(start)
                    payload = source.read()
                if not payload or (expected is not None and payload != expected):
                    raise ValueError("changed station fields")
                expected = payload
                print("bytes", len(payload), hashlib.sha256(payload).hexdigest(), sep=",", file=log)
        for proc, _, _ in tests:
            if proc.wait():
                raise RuntimeError(proc.args)


if __name__ == "__main__":
    main()
