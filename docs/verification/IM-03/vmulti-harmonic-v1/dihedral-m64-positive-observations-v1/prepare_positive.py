"""Keep the previous representative archive and proof lineage, changing only the kernel."""
from pathlib import Path
from hashlib import sha256
import sys

root,out=map(Path,sys.argv[1:])
prior=root/"docs/verification/IM-03/vmulti-harmonic-v1/dihedral-m64-even-chord-v1"
source=prior/"half_archive.py"
raw=source.read_bytes()
if sha256(raw).hexdigest()!="78fa3bdbf334fc85452955b28c8a8c164d32905750818646f76c8ae6048240a7":
    raise SystemExit("Changed representative ideal archive source")
updates=(
    (b"SIZE,0.",b"SIZE,1e-5"),
    (b"core_m=0.",b"core_m=1e-5"),
    (b"wings,0.,part,order",b"wings,1e-5,part,order"),
    (b"panels,0.).astype",b"panels,1e-5).astype"),
)
for old,new in updates:
    if raw.count(old)!=(3 if old==b"wings,0.,part,order" else 1):
        raise ValueError(f"Wrong positive specialization anchor {old!r}")
    raw=raw.replace(old,new)
out.mkdir(parents=True,exist_ok=True)
target=out/"half_archive.py"
if target.exists() and target.read_bytes()!=raw:
    raise ValueError("Existing positive derivation would change")
target.write_bytes(raw)
print(sha256(raw).hexdigest())
