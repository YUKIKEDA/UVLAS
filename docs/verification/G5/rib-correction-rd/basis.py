"""Export the independent polynomial columns of the middle rib background."""

from pathlib import Path

s = Path("../spar-global-rd/assembled.cpp").read_text()
print(s[: s.index("PgGraph panel")])
print(s[s.index("constexpr unsigned prime") : s.index("void rank(")])
flat = Path("../rib-trace-rd/flat.inc").read_text()
print(flat[: flat.index("        return static_cast<unsigned>(bank.size())")])
print("""
        for (const auto& [key,col] : bank) {
            for(const auto& [row,value] : col) std::cout<<row<<" "<<value<<" ";
            std::cout<<"\\n";
        }
        return static_cast<unsigned>(bank.size());
    }
};
}
int main(){
    auto dict=PgDictionary::make(PgGraph{2,0,Q(10,3),0,{}},{21,933,10000000,1000000,2000000000});
    if(!dict)return 1;
    const auto& cells=dict->data().cells;
    Selection s(cells.front().columns.size());
    for(const auto& cell:cells)s.add(cell);
    if(s.rank(false)!=224)return 1;
}
""")
