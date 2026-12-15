"""Specialize the immutable all-row 3D proof to the preplanned axis grids."""
from hashlib import sha256
from pathlib import Path
import sys

source,destination=map(Path,sys.argv[1:3])
raw=source.read_bytes()
if sha256(raw).hexdigest()!="322140f47311f302003689820222afb390ae4123223f7dc1b25ed71739b9cc80":
    raise SystemExit("The previous 3D interval proof source changed")
guard=b"    if angle!=5 or [m,n] not in ([2,8],[16,64]):"
if raw.count(guard)!=1:
    raise SystemExit("Cannot identify the permitted grids in the 3D proof")
extension=b"    if angle!=5 or [m,n] not in ([32,64],[16,128],[8,64],[16,32]):"
if sys.argv[3:]==["first-mixed-anchor"]:
    extension=b"    if angle!=5 or [m,n]!=[8,32]:"
elif sys.argv[3:]:
    raise SystemExit("Unexpected derived proof role")
code=raw.replace(guard,extension)
if destination.exists():
    if destination.read_bytes()!=code:
        raise SystemExit("Different derived 3D proof")
else:
    destination.parent.mkdir(parents=True,exist_ok=True)
    destination.write_bytes(code)

dual_source=source.with_name("dual_dihedral.py")
dual=dual_source.read_bytes()
if sha256(dual).hexdigest()!="288ef75c55bf9a26725cc1d875d724372fccaa64087538d28de6f00e3f95f4fb":
    raise SystemExit("The previous 3D dual verifier source changed")
dual_destination=destination.with_name("dual_dihedral.py")
if dual_destination.exists():
    if dual_destination.read_bytes()!=dual:
        raise SystemExit("Different paired 3D dual verifier")
else:
    dual_destination.write_bytes(dual)
