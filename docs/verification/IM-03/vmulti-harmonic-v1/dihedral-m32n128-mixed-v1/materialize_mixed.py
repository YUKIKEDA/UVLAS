"""Derive isolated mixed-grid runners without changing prior proof sources."""
from hashlib import sha256
from pathlib import Path
import sys

base,out=map(Path,sys.argv[1:])
cases=(
    ("dihedral-fine-axes-v1/archive_axis.py","mixed_archive.py",
     "3caf0b1cc91b23a8ed801361a745242fa9034cd3b62e5d1e2947ee17260183b9",
     b"GRIDS=((32,64),(16,128),(8,64),(16,32),(8,32))",b"GRIDS=((32,128),)"),
    ("dihedral-m16n64-continuous-v1/certify_dihedral.py","certify_dihedral.py",
     "322140f47311f302003689820222afb390ae4123223f7dc1b25ed71739b9cc80",
     b"    if angle!=5 or [m,n] not in ([2,8],[16,64]):",b"    if angle!=5 or [m,n]!=[32,128]:"),
    ("dihedral-m16n64-continuous-v1/dual_dihedral.py","dual_dihedral.py",
     "288ef75c55bf9a26725cc1d875d724372fccaa64087538d28de6f00e3f95f4fb",None,None),
)
out.mkdir(parents=True,exist_ok=True)
for source,destination,digest,old,new in cases:
    raw=(base/source).read_bytes()
    if sha256(raw).hexdigest()!=digest or (old is not None and raw.count(old)!=1):
        raise SystemExit(f"Frozen 5-degree proof source changed: {source}")
    formed=raw if old is None else raw.replace(old,new)
    path=out/destination
    if path.exists() and path.read_bytes()!=formed:
        raise SystemExit(f"Derived mixed-grid source changed: {destination}")
    path.write_bytes(formed)
