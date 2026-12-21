"""Linux G1 study. One CLI invocation per sample, including startup and JSON output."""

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(__file__).resolve().parent / "examples"
cli = Path(sys.argv[1]).resolve()
s, a, order = map(int, sys.argv[2:5])
case = json.loads((root / "plate.json").read_bytes())
case["plate"].update(nx=s, ny=2 * s)
case["aero"].update(nx=a, ny=2 * a, spacing="cosine", edge_velocity=sys.argv[5])
case["order"] = order
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "plate.json"
    path.write_text(json.dumps(case), encoding="utf8")
    shutil.copy(root / "si.json", path.parent / "si.json")
    timing = path.parent / "cost"
    run = subprocess.run(
        ["/usr/bin/time", "-o", str(timing), "-f", "%e %M", str(cli), "run", str(path)],
        capture_output=True,
        check=False,
    )
    if run.returncode:
        raise RuntimeError((run.stdout, run.stderr))
    seconds, peak = timing.read_text().split()
    result = json.loads(run.stdout)
    print(
        json.dumps(
            {
                "structure": s,
                "aero": a,
                "order": order,
                "seconds": float(seconds),
                "peak_KiB": int(peak),
                **result,
            }
        )
    )
