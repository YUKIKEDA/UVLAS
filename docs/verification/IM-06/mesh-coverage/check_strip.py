"""Generate two Gmsh strips and classify the intersection independently."""

import sys
from fractions import Fraction
from pathlib import Path


def inspect(last):
    # Each edge is parallel to the y axis. Faces 701 and 703 share no nodes.
    nodes = [(x, y, z) for x, z in ((0, 0), (4, 0), (2, 2), (2, last)) for y in (0, 2)]
    points = "\n".join(" ".join(map(str, point)) for point in nodes)
    mesh = f"""$MeshFormat
4.1 0 8
$EndMeshFormat
$Entities
0 0 1 0
17 0 0 -1 4 2 2 1 7 0
$EndEntities
$Nodes
1 8 1 8
2 17 0 8
1 2 3 4 5 6 7 8
{points}
$EndNodes
$Elements
1 3 701 703
2 17 3 3
701 1 3 4 2
702 3 5 6 4
703 5 7 8 6
$EndElements
"""
    x, _, start = nodes[4]
    end = nodes[6][2]
    fraction = Fraction(nodes[0][2] - start, end - start)
    y = Fraction(nodes[4][1] + nodes[5][1], 2)
    hit = (
        0 < fraction < 1
        and nodes[0][0] < x < nodes[2][0]
        and nodes[0][1] < y < nodes[1][1]
    )
    if hit != (last < 0):
        raise ValueError((fraction, x, y))
    print(last, fraction, x, y, hit)
    return mesh


if __name__ == "__main__":
    for label, z in (("apart", 1), ("cross", -1)):
        (Path(sys.argv[1]) / (label + ".msh")).write_text(inspect(z), encoding="ascii")
