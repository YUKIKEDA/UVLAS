"""Emit exactly the same local columns and assigned endpoints for sparse elimination."""

import sys
from pathlib import Path

raw = Path(sys.argv[1]).read_text()
a = raw.index("    Echelon bank;")
b = raw.index("        auto cols =", a)
c = raw.index("        std::stable_sort", b)
d = raw.index("    unsigned variable =", c)
e = raw.index("                        if (!insert(bank", d)
f = raw.index("                }\n            }\n        }\n        std::cerr", e)
g = raw.index("    if (!out)", f)
print(
    raw[:a]
    + """
    std::ofstream out(base+"/"+std::to_string(row)+".raw");
    auto emit=[&](const Terms& col) {
        for (auto [key,value]:integral(col,false))out<<key<<' '<<value<<' ';
        out<<'\\n';
    };
    for(unsigned p=0;p<5;++p){
"""
    + raw[b:c]
    + """
        for(const auto& column:cols)emit(column);
    }
    out<<"trace\\n";
"""
    + raw[d:e]
    + """
                        emit(poly);
                    }
                }
            }
        }
    }
"""
    + raw[g:]
)
