"""Integer and modular volume ranks in every clipped PG chart."""

import sys
from pathlib import Path

from generate import wing

tail = bool(int(sys.argv[1]))
width = 5 if tail else 6
size = 35 if tail else 96
s = wing(tail)
print(s[: s.index("void rank(")])
selection = Path("../spar-supported-basis-rd/select.inc").read_text()
code = selection[selection.index("void panel_data") : selection.index("    Echelon bank;")]
code = code.replace("const std::string& base", "bool modular").replace(
    "index / 4, j = index % 4", f"index / {width}, j = index % {width}"
)
code = code.replace(
    "auto traces = local(index, true, true);",
    "const auto& traces = d->data().cells.front().columns;",
)
code = code.replace("integral(b, false)", "integral(b, modular)")
if tail:
    code = code.replace("Q(1, 75)", "Q(21,2500)").replace("Q(1, 11250)", "Q(441,12500000)")
print(f"constexpr unsigned count={size};")
print(code)
print(Path("volume.inc").read_text())
