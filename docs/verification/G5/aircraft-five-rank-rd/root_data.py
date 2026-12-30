"""Emit the true lower-face cell along with the trace columns."""

from pathlib import Path

from trial import source

s = source()
print(s[: s.index("void rank(")])
print(Path("root_data.inc").read_text())
