"""Record elapsed and CPU seconds, maximum RSS and hashes of the exact inputs."""

import hashlib
import json
import sys
from pathlib import Path

folder = Path(sys.argv[1])
out = {}
for name in ("prepare", "400-0", "400-1", "827-0", "827-1", "check"):
    wall, user, kernel, rss = (folder / f"{name}.time").read_text().split()
    out[name] = {
        "seconds": float(wall),
        "user": float(user),
        "system": float(kernel),
        "peak_kib": int(rss),
    }
out["sha256"] = {
    f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(folder.glob("*.rows"))
}
print(json.dumps(out, indent=2, allow_nan=False))
