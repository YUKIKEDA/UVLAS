"""Reuse the integer column operations on actual flat PG dictionaries."""

from pathlib import Path

s = Path("../spar-global-rd/assembled.cpp").read_text()
print(s[: s.index("PgGraph panel")])
print(s[s.index("constexpr unsigned prime") : s.index("void rank(")])
print(Path("flat.inc").read_text())
