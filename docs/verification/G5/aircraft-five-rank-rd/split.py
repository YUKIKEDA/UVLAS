"""Retain every seam while collecting the two overlaps in each four-span block."""

from pathlib import Path

from trial import source

s = source()
print(s[: s.index("void rank(")])
body = Path("../aircraft-five-rd/pieces.inc").read_text()
body = body.replace("i % 20 || i >= 80", "i % 20 != 10 || i > 50")
body = body.replace(
    "void run(unsigned begin) {", "void run(unsigned begin) { std::map<unsigned, Sparse> seen[2];"
)
body = body.replace(
    "for (const auto& col : cols) {",
    """for (const auto& col : cols) {
            Sparse data;
            for(const auto& [i,x]:integral(col,true))
                data[i<16384?i+index*16384:80*16384+i]=x;
            auto& bank=seen[(index-begin)/10];
            while(!data.empty()){
                const auto k=data.begin()->first;
                auto old=bank.find(k);
                if(old==bank.end()){
                    bank.emplace(k,std::move(data));
                    break;
                }
                cancel(data,old->second,true);
            }""",
)
print(
    body.replace(
        "    }\n}\n}",
        """    }
    std::cerr<<seen[0].size()<<","<<seen[1].size()<<std::endl;
}
}""",
    )
)
