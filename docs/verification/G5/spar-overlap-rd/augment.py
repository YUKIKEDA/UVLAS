"""Add local zero-trace rows to the frozen exact global rank experiment."""

import hashlib
import sys
from pathlib import Path

SHA = "d3702653dd400b28568fe4c32c48126966fe59b367ddd8edf5ad485140a3ec60"
BOND = """
    // Local trace coefficient indices are below the global interface rows.
    // Once a panel is eliminated, the local row range is free for reuse.
    if(j < 2) {
        const Q z(-1,150);
        for(const auto& cell:cells){
            if(cell.s!=(j==0 ? 3U : 0U)) continue;
            for (unsigned k=0;k<cell.columns.size();++k){
                auto add=[&](const Coefficients& term,unsigned field,const Q& factor){
                    for(const auto& [key,value]:term){
                        if(key.first>=32 || key.second>=32)throw std::runtime_error("degree");
                        const unsigned code=((cell.t*2+field)*32+key.first)*32+key.second;
                        cols[k][code]+=factor*value;
                    }
                };
                const auto& b=cell.columns[k];
                add(b.r,0,1);
                add(b.c,0,z*z/2);
                add(b.p,1,z);
            }
        }
    }
    return cols;
"""
FRONT = """
        // Later columns cannot touch earlier interfaces. Earlier pivots
        // cannot reappear because each pivot is the lowest row of its column.
        const unsigned boundary=8192+2*(index+1)*1024;
        const auto first=pivots.lower_bound(boundary);
        retired+=static_cast<unsigned>(std::distance(pivots.begin(),first));
        pivots.erase(pivots.begin(),first);
        std::cout<<index<<","<<retired+pivots.size()<<std::endl;
"""


def source(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA:
        raise ValueError("unexpected global rank source")
    text = raw.decode()
    for old, new in [
        ("side * 1024 + piece * 128", "8192 + side * 1024 + piece * 128"),
        ("    return cols;", BOND),
        (
            "    std::map<unsigned, Sparse> pivots;",
            "    unsigned retired=0; std::map<unsigned, Sparse> pivots;",
        ),
        ('        std::cout << index << "," << pivots.size() << std::endl;', FRONT),
        ("std::stoi(argv[2]) != 0", "true"),
        ("argc != 4", "argc != 3"),
        ("std::stoi(argv[3]) != 0", "std::stoi(argv[2]) != 0"),
    ]:
        if text.count(old) != 1:
            raise ValueError(old)
        text = text.replace(old, new)
    return text


if __name__ == "__main__":
    print(source(Path(sys.argv[1])))
