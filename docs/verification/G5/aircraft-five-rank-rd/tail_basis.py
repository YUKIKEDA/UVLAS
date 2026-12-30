"""Use the five-column tail of the revised trial and its existing exact rank."""

from pathlib import Path

from generate import wing

raw = wing(True)
selection = Path("../spar-supported-basis-rd/select.inc").read_text()
selection = (
    selection[: selection.index("    Echelon bank;")]
    .replace("const std::string& base", "std::vector<Terms>& kept")
    .replace("index / 4, j = index % 4", "index / 5, j = index % 5")
    .replace("Q(1, 75)", "Q(21,2500)")
    .replace("Q(1, 11250)", "Q(441,12500000)")
)
print(raw[: raw.index("void rank(")])
print(selection)
print(Path("../aircraft-count-rd/kernel.inc").read_text().replace("panel_id < 28", "panel_id < 35"))
