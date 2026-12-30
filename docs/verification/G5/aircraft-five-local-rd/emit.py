"""Save exact selected coefficients during the previously measured sparse assembly."""

import sys
from pathlib import Path

source = Path(sys.argv[1]).read_text()
for key, value in [
    (
        "void panel_data(",
        """std::vector<Q> multipliers;
std::string prefix;
void panel_data(""",
    ),
    (
        "    std::vector<Sparse> coeff;",
        """    std::ofstream vol(prefix + std::to_string(index) + ".vol");
    std::vector<Q> conversion;
    std::vector<Sparse> coeff;""",
    ),
    (
        "        coeff.push_back(integral(b, false));",
        """        coeff.push_back(integral(b, false));
        const auto& c=coeff.back();
        conversion.push_back(c.empty()?Q(0):Q(c.begin()->second)/b.at(c.begin()->first));""",
    ),
    (
        "selected.push_back(1024ULL*index+id);",
        """selected.push_back(1024ULL*index+id);
        multipliers.push_back(conversion.at(id));
        for(const auto& [term,value]:coeff[id]) if(value!=0) vol<<term<<' '<<value<<' ';
        vol<<'\\n';
        if(!vol)throw std::runtime_error("volume");""",
    ),
    ("    write(selected);", Path("dump.inc").read_text() + "\n    write(selected);"),
    ("    solve(argv[1]);", '    prefix=std::string(argv[1])+"-";solve(argv[1]);'),
]:
    assert source.count(key) == 1, key
    source = source.replace(key, value)
print(source)
