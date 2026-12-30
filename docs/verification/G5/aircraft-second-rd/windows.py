"""Restrict columns to a span window without dropping any physical edge rows."""

import sys

from export import BODY, emit

start = int(sys.argv[1])
assert start in (3, 7, 11)
raw = BODY
raw = raw.replace("index=0; index<49;", f"index={start * 6}; index<{(start + 5) * 6};")
raw = raw.replace("void write() {", "void write() {std::map<unsigned, Sparse> overlap;")
raw = raw.replace(
    "for(const auto& terms:cols) {",
    """for(const auto& terms:cols) {
            if(index<"""
    + str((start + 1) * 6)
    + """){
                auto x=integral(terms,true);
                while(!x.empty()){
                    auto k=x.begin()->first;
                    auto old=overlap.find(k);
                    if(old==overlap.end()){ overlap.emplace(k,std::move(x));break; }
                    cancel(x,old->second,true);
                }
            }
""",
)
raw = raw.replace("    }\n}", "    }\n    std::cerr<<overlap.size()<<std::endl;\n}")
emit(raw)
