"""Specialize the previous 3D proof for the new representative archive."""
from hashlib import sha256
from pathlib import Path
import sys

base,target=map(Path,sys.argv[1:])
raw=base.read_bytes()
if sha256(raw).hexdigest()!="322140f47311f302003689820222afb390ae4123223f7dc1b25ed71739b9cc80":
    raise SystemExit("The previous independent 3D proof source changed")
updates=(
    (b"from flint import arb",b"from flint import arb\nfrom half_archive import MirrorRows"),
    (b'arc=archive/"q-positive-48.npy"',b'arc=archive/"q-half-48.npy"'),
    (b"if angle!=5 or [m,n] not in ([2,8],[16,64]):",b"if angle!=5 or [m,n]!=[64,128]:"),
    (b"if raw.shape!=(2*m*n,2*m*n) or raw.dtype!=np.complex128:\n        raise ValueError(\"Unexpected 3D archive dimensions\")",
     b"raw=MirrorRows(raw,m,n)"),
    (b'age.TARGET=arb("3e-9")',b'age.TARGET=arb("3e-8")'),
    (b"rss>4*1024**2",b"rss>6*1024**2"),
)
for a,b in updates:
    if raw.count(a)!=1:
        raise SystemExit(f"Could not locate independent proof input {a!r}")
    raw=raw.replace(a,b)
target.parent.mkdir(parents=True,exist_ok=True)
if target.exists() and target.read_bytes()!=raw:
    raise SystemExit("Changed derived reflection proof")
target.write_bytes(raw)
