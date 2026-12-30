"""Assemble the full root constraint together with the original PG columns."""

from pathlib import Path

from trial import source

raw = source()
print(raw[: raw.index("void rank(")])
print(Path("marker.inc").read_text())
selection = Path("../spar-supported-basis-rd/select.inc").read_text()
selection = selection[: selection.index("    Echelon bank;")]
selection = selection.replace("const std::string& base", "std::vector<Terms>& kept").replace(
    "index / 4, j = index % 4", "index / 5, j = index % 5"
)
selection = selection.replace(
    "    std::vector<Sparse> coeff;",
    """    for(auto& column : traces) {
        Terms terms;
        for(const auto& [k,v]:column) terms[k<16384 ? k+index*16384 : 80*16384+k]=v;
        column=std::move(terms);
    }
    std::vector<Sparse> coeff;""",
).replace(
    "b[term] += scale * x;",
    """b[term] += scale * x;
                    if(index==3 && term<3072 && x!=0)append(traces[id],term,scale*x);""",
)
print(selection)
test = Path("../aircraft-count-rd/kernel.inc").read_text()
test = test.replace("1U << 20", "1U << 22").replace("panel_id < 28", "panel_id < 80")
test = test.replace(
    "    Echelon bank;",
    """    for(unsigned j=1; j<=4; ++j){
        Terms column;
        int bin=1;
        for(unsigned k=0;k<=j;++k){
            append(column,k,bin);
            bin=bin*static_cast<int>(j-k)/static_cast<int>(k+1);
        }
        traces.push_back(std::move(column));
    }
    Echelon bank;""",
)
test = test.replace("    solve();", "    input();\n    solve();")
print(test)
