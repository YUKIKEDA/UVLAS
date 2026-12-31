"""Detect changes of the master chart inside unsplit vertical integration groups."""

import cells
import domain
import join
import numpy as np
from edge import invert
from geometry import SCALE, B


def count():
    rows = []
    for m in join.members():
        for k in range(m.count):
            # For a fixed through-thickness station, read the first depth point
            # in each of the eleven longitudinal Gauss lines.
            g = domain.quadrature(m, k).reshape(6, -1, 4, 11, 11)[:, :, 0, :, 0]
            w = g[2].ravel()
            x, y = m.horizontal(g[3].ravel(), w)
            _, a, v = invert(x, y)
            r = (v / 0.075).astype(int)
            t = v / 0.075 - r
            c = 0.4 - v / 6
            p = (5 * a / c).astype(int)
            i = (4 * (5 * a - p * c) / (0.4 - r * 0.0125)).astype(int)
            width = (0.1 + B * y - x) / SCALE
            col = np.sum(width >= cells.transverse(t, r)[0], axis=0) - 1

            def changes(values):
                return int(np.count_nonzero(np.ptp(values.reshape(-1, 11), axis=1)))

            rows.append(
                {
                    "member": "rib" if m.mid else "web",
                    "position": m.mid,
                    "part": m.part,
                    "panel": k,
                    "groups": len(w) // 11,
                    "span": changes(4 * r + (4 * t).astype(int)),
                    "chord": changes(4 * p + i),
                    "auxiliary": changes(col),
                }
            )
    return rows
