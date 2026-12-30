"""Generate the supported root bay constraints using the original rank experiment."""

from pathlib import Path

from augment import source

raw = source(Path("../spar-global-rd/assembled.cpp"))
head = raw[: raw.index("void rank(")]
for old, new in [
    ('"structure/pg_dictionary.hpp"', '"structure/pg_rank.hpp"'),
    ("8192 + side", "16384 + side"),
    ("cols[k][code]", "cols[k][j*8192+code]"),
]:
    if head.count(old) != 1:
        raise ValueError(old)
    head = head.replace(old, new)
start = head.index("        if (i < 15) {")
head = head[:start] + head[head.index("        }\n    }", start) + 10 :]
print(head)
print(Path("basis.inc").read_text())
