"""Check the retained 6/7/8 m/s sweep and its restart after either interior checkpoint."""

import argparse
import hashlib
import json
import struct
from pathlib import Path


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def inputs(root):
    case = (root / "case.json").read_bytes()
    source = (root / "source.si").read_bytes()
    si = json.loads(source)
    require(si["source_byte_count"] == len(case) and si["source_sha256"] == digest(case), root)
    limits = json.loads(case)["resources"]
    return (
        digest(case),
        digest(source),
        limits["maximum_wall_seconds"] * 10**9,
        limits["maximum_total_iterations"],
    )


def read(root, n, limits, previous=None):
    path = root / "history" / f"checkpoint-{n}"
    manifest = json.loads((path / "manifest.json").read_bytes())
    require(manifest["schema"] == "uvlas.checkpoint/1" and manifest["byte_order"] == "little", path)
    names = {
        "execution_binding_v1",
        "execution_environment_v1",
        "resume-budget-v1",
        "flutter_queue_v1",
        "flutter_scan_v1_1",
    }
    names.update(f"flutter_{kind}_v1_{i}" for kind in ("point", "regular") for i in range(1, n + 1))
    require(
        {f.name for f in path.iterdir()}
        == {"manifest.json"} | {f"chunk-{name}.bin" for name in names},
        path,
    )
    entries = manifest["chunks"]
    require(len(entries) == len(names) and {e["name"] for e in entries} == names, path)
    data = {}
    for e in entries:
        name = e["name"]
        raw = (path / f"chunk-{name}.bin").read_bytes()
        require(
            e["dtype"] == "u64"
            and len(raw) > 0
            and len(raw) % 8 == 0
            and e["shape"] == [len(raw) // 8]
            and e["bytes"] == len(raw)
            and e["sha256"] == digest(raw),
            (path, name),
        )
        if name == "resume-budget-v1":
            budget = struct.unpack("<4Q", raw)
        elif name != "execution_binding_v1":
            data[name] = e["sha256"]
    require(budget[::2] == limits and 0 < budget[1] <= limits[0] and budget[3] <= limits[1], budget)
    identity = manifest["fingerprints"]
    require(
        set(identity)
        == {"model", "basis", "material", "constraint", "algorithm", "precision", "version"},
        path,
    )
    if previous:
        old, prior, ids = previous
        require(ids == identity and prior[1] < budget[1] and prior[3] <= budget[3], path)
        for name, value in old.items():
            if name.startswith(("flutter_regular_", "flutter_point_", "execution_environment_")):
                require(data[name] == value, (path, name))
    return data, budget, identity


def compare_checkpoints(a, b, through, independent=False, *, resume_after=1):
    require(1 <= resume_after <= through <= 3 and resume_after <= 2, "checkpoint range")
    require(not independent or resume_after == 1, "independent comparison has no restart")
    config = inputs(a)
    require(config == inputs(b), "different Case or SI")
    limits = config[2:]
    left = right = None
    if not independent:
        for n in range(1, resume_after + 1):
            left = right = read(a, n, limits, left)
            print("saved", n, left[1])
        for n in range(1, resume_after + 1):
            require(not (b / "history" / f"checkpoint-{n}").exists(), "republished parent")
    for n in range(1 if independent else resume_after + 1, through + 1):
        left = read(a, n, limits, left)
        right = read(b, n, limits, right)
        skip = {"execution_environment_v1"} if independent else set()
        require(left[1][3] == right[1][3] and left[2] == right[2], n)
        for name in left[0].keys() - skip:
            require(left[0][name] == right[0][name], (n, name))
        print("matched", n, left[1], right[1])


def compare(a, b, through, independent=False, *, resume_after=1):
    compare_checkpoints(a, b, through, independent, resume_after=resume_after)
    if through == 3:
        status = (a / "results/status.json").read_bytes()
        require(status == (b / "results/status.json").read_bytes(), "different status")
        result = json.loads(status)
        require(
            result["last_accepted"] == 3
            and result["accepted_trial"]["speed_m_s"] == "8"
            and result["pending_trial"] is None,
            result,
        )
        print("matched terminal status", result["ok"], result.get("operation"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("continuous", type=Path)
    parser.add_argument("other", type=Path)
    parser.add_argument("--through", type=int, choices=(1, 2, 3), default=3)
    parser.add_argument(
        "--independent",
        action="store_true",
        help="compare two continuous runs across builds, excluding environment identity",
    )
    parser.add_argument("--resume-after", type=int, choices=(1, 2), default=1)
    args = parser.parse_args()
    compare(
        args.continuous, args.other, args.through, args.independent, resume_after=args.resume_after
    )
