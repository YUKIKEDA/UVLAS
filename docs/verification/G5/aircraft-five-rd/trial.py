"""Change the chord division and contact cells in the previous exact assembly."""

import sys
from pathlib import Path

from generate import wing


def source():
    s = wing(False)
    for a, b in (
        ("6 * length", "5 * length"),
        ("c * j / 6", "c * j / 5"),
        ("Q(j, 36)", "Q(j, 30)"),
        ("index < 96", "index < 80"),
        ("index / 6, j = index % 6", "index / 5, j = index % 5"),
        ("if (j < 5)", "if (j < 4)"),
        ("2 * index + 12", "2 * index + 10"),
        ("cell.s!=1 && cell.s!=2", "cell.s!=0 && cell.s!=1"),
        ("8192*(cell.s-1)", "8192*cell.s"),
    ):
        if s.count(a) != 1:
            raise ValueError(a)
        s = s.replace(a, b)
    return s


def volume(s):
    code = Path("../spar-supported-basis-rd/select.inc").read_text()
    code = code[code.index("void panel_data") : code.index("    Echelon bank;")]
    code = code.replace("const std::string& base", "bool modular").replace(
        "index / 4, j = index % 4", "index / 5, j = index % 5"
    )
    code = code.replace(
        "auto traces = local(index, true, true);",
        "const auto& traces = d->data().cells.front().columns;",
    )
    code = code.replace("integral(b, false)", "integral(b, modular)")
    print(s[: s.index("void rank(")])
    print("constexpr unsigned count=80;")
    print(code)
    print(Path("../aircraft-second-rd/volume.inc").read_text())


if __name__ == "__main__":
    s = source()
    if sys.argv[1] == "volume":
        volume(s)
    elif sys.argv[1] == "trace":
        print(s)
    else:
        print(s[: s.index("void rank(")])
        print(Path("pieces.inc").read_text())
