"""Select independent local volume columns, then solve for free tail coordinates."""

from pathlib import Path

from tail import generate

raw = generate()
head = raw[: raw.index("void rank(")]
selection = Path("../spar-supported-basis-rd/select.inc").read_text()
selection = (
    selection[: selection.index("    Echelon bank;")]
    .replace("const std::string& base", "std::vector<Terms>& kept")
    .replace("Q(1, 75)", "Q(21,2500)")
    .replace("Q(1, 11250)", "Q(441,12500000)")
)
print(head)
print(selection)
print(Path("kernel.inc").read_text())
