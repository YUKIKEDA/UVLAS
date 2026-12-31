"""Expose the selected volume and strip constraints before global elimination."""

import sys
from pathlib import Path

source = Path(sys.argv[1]).read_text().split("void solve() {")[0]
source = source.replace("if(index==3 && term<3072 && x!=0)append(traces[id],term,scale*x);", "")
source = source.replace("void panel_data(", "std::string prefix;\nvoid panel_data(")
source = source.replace(
    "Echelon volume;",
    """std::ofstream out(prefix+std::to_string(index)+".vol");
Echelon volume;""",
)
source = source.replace(
    "kept.push_back(std::move(traces[id]));",
    """for(const auto& [term,value]:coeff[id]) if(value!=0)out << term << ' ' << value << ' ';
        out << '\\n';
        if(!out)throw std::runtime_error("output");
        kept.push_back(std::move(traces[id]));""",
)
print("#include <fstream>")
print(source)
print(Path("exact.inc").read_text())
