"""Keep each span trace in its original local chart until integer elimination."""

from pathlib import Path

from augment import source

head = source(Path("../spar-global-rd/assembled.cpp"))
head = head[: head.index("void rank(")]
start = head.index("        if (i > 0 || support)")
end = head.index("    if(j < 2)", start)
head = (
    head[:start]
    + """
        edge(512+j,s,false).add(cells[4*s],0,1,-1,0,1);
        edge(516+j,s,false).add(cells[4*s+3],0,1,1,0,1);
    }
"""
    + head[end:]
)
head = head.replace("8192 + side", "16384 + side").replace("cols[k][code]", "cols[k][8192*j+code]")
print("#include <fstream>")
print(head)
print(Path("common.inc").read_text())
