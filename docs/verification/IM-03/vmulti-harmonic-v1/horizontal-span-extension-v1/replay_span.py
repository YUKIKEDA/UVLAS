"""Reuse the existing horizontal solve and report progress without changing its rows."""
import json
from pathlib import Path
import sys

from horizontal_wake import reduce_wake, verify_sample
from refine_grid import load_inputs, solve_grid


def main(repo, output):
    if output.exists():
        raise FileExistsError(output)
    ref,frozen=load_inputs(repo)
    rows=verify_sample(ref,16,128)
    print(json.dumps({'direct_receiver_checks':rows}),flush=True)
    paired=reduce_wake(ref)
    batches=0
    def track(*args):
        nonlocal batches
        value=paired(*args)
        batches += 1
        if batches % 16 == 0:
            print(f'Wake quadrature receiver batches: {batches}/128',flush=True)
        return value
    ref.additive_wake=track
    result=solve_grid(ref,frozen,0,16,128)
    result['horizontal_reduction_direct_sample']=rows
    with output.open('x',encoding='utf-8',newline='\n') as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write('\n')
    print(json.dumps(result['checks']),flush=True)


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
