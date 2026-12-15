"""Check that all M64 frozen release static entries retain their original batch bits."""
import argparse
from pathlib import Path

import check_frozen_shape as layout
from inverse_probe import M64_SHA

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    args=p.parse_args()
    layout.M=64
    layout.Q48_SHA=M64_SHA
    layout.main(args.repo,args.archive)
