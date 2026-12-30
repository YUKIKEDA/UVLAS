"""End-clamped PG strips in a constant physical chart with free outer edges."""

from pathlib import Path

s = Path("../spar-global-rd/assembled.cpp").read_text()
print(s[: s.index("PgGraph panel")])
print(Path("chart.inc").read_text())
print(s[s.index("struct Edge") : s.index("std::vector<Terms> local")])
print(s[s.index("constexpr unsigned prime") : s.index("void rank(")])
print(Path("../spar-supported-basis-rd/select.inc").read_text().split("void panel_data")[0])
print(Path("strip.inc").read_text())
