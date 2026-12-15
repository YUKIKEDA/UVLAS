"""Run one static file operation in a fresh Python process for IO4-02 and V-STATE."""

import importlib
import importlib.util
import sys
from pathlib import Path

sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
uvlas = importlib.import_module("_uvlas")
action = sys.argv[2]
if action == "save":
    spec = importlib.util.spec_from_file_location("_uvlas_fixture", uvlas.__file__)
    fixture = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fixture)
    fixture.save_initial()
    sys.exit(0)
if action == "run":
    reply = uvlas.run("case.json", si_requirements="requests.json")
elif action == "resume":
    reply = uvlas.resume("checkpoint-7", case="input/case.json", si_requirements="requests.json")
else:
    raise ValueError(action)
if not reply.ok:
    print(reply.diagnostic, file=sys.stderr)
    if reply.failure.code == uvlas.FailureCode.InvalidInput:
        sys.exit(2)
    sys.exit(5 if reply.failure.code == uvlas.FailureCode.ResourceExceeded else 1)
owned = reply.value
del reply
sys.stdout.buffer.write(owned)
