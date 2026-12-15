"""Two force errors must fail the independent displacement check."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

program=Path("axial.py").read_text()
for name,old,new in (("unweighted-edge","2 if j in (0,N) else 1","1"),
                     ("reversed-force","float(p/","float(-p/")):
    if program.count(old) != 1: raise RuntimeError("invalid test mutation")
    with TemporaryDirectory() as td:
        path=Path(td)/'trial.py'
        path.write_text(program.replace(old,new))
        completed=subprocess.run([sys.executable,str(path),'1/268435456',str(Path(td)/'out.json')],
                                 text=True,capture_output=True,timeout=60)
        if completed.returncode==0 or "Nonuniform or incorrect displacement" not in completed.stderr:
            raise RuntimeError(name+' '+completed.stderr)
        print(name,completed.stdout.strip().splitlines()[-1])
