"""Estimate local support dimensions with the same modular pivots."""

from pathlib import Path

script = Path("select.inc").read_text()
print("""#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
constexpr unsigned prime=2147483647;
""")
print(script[: script.index("Mod reduce(")])
print(Path("windows.inc").read_text())
