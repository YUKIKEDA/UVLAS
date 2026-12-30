"""Compile the identical A5-04 geometry and local rank proof."""

from pathlib import Path

raw = Path("../spar-global-rd/assembled.cpp").read_text()
print(raw[: raw.index("struct Edge")].replace("pg_dictionary.hpp", "pg_rank.hpp"))
print(Path("selected.inc").read_text())
