"""Change the vertical quadrature orders while retaining all integration regions."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import domain
import web_action

output = Path(os.environ["JET_TAIL"])


def run(order):
    folder = output / str(order)
    folder.mkdir(exist_ok=True)
    basic = domain.gauss

    def rule(a, b, n):
        assert n in (4, 11)
        return basic(a, b, order if n == 11 else order - 9)

    with patch.object(web_action, "OUT", folder), patch.object(domain, "gauss", rule):
        for group in range(4):
            web_action.main(str(group))


if __name__ == "__main__":
    run(int(sys.argv[1]))
