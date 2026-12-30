"""Reuse the complete supported constraints with per-panel contact row IDs."""

from pathlib import Path

from augment import source

raw = source(Path("../spar-global-rd/assembled.cpp"))
head = raw[: raw.index("void rank(")]
head = head.replace("8192 + side", "524288 + side").replace(
    "cols[k][code]", "cols[k][index*8192+code]"
)
print("#include <fstream>")
print(head)
print(Path("select.inc").read_text())
