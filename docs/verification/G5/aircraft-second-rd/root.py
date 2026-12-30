"""Upper bound the independent extra root constraints by one cell's span."""

from pathlib import Path

from generate import wing

s = wing(False)
print(s[: s.index("void rank(")])
print(Path("root.inc").read_text())
