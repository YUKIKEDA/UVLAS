"""Integrate both physical fields together, without an intervening transpose."""

import sys
from unittest.mock import patch

from batch import cells, coupled, mainwing, select, strip

if __name__ == "__main__":
    select(16)
    with patch.object(cells, "projected", coupled.projected):
        data = mainwing.contact()
        for row in range(int(sys.argv[3]), 16, 4):
            strip(row, 16, data, gram=True)
