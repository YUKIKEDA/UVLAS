"""Instrument the same exact elimination to record the chosen sparse system."""

import sys
from pathlib import Path

raw = Path(sys.argv[1]).read_text()
for old, new in [
    ("void panel_data(", "extern std::vector<std::uint64_t> selected;\nvoid panel_data("),
    ("kept.push_back(", "selected.push_back(1024ULL*index+id);\n            kept.push_back("),
    ("void solve() {", Path("csr.inc").read_text() + "\nvoid solve(const char* path) {"),
    ('    std::cout << "{', '    store(path,traces,bank,dependent);\n    std::cout << "{'),
    ("int main() {", "int main(int argc,char** argv){ if(argc!=2)return 2;"),
    ("    solve();", "    solve(argv[1]);"),
]:
    if raw.count(old) != 1:
        raise ValueError(old)
    raw = raw.replace(old, new)
print("#include <fstream>")
print(raw)
