"""Report progress around the verified file-backed solver."""
import json
import resource
import sys

import joint_preflight as route

raw_buckets = route.batches
raw_solve = route.solve_from_file
raw_check = route.horizontal_wake.verify_sample
sequence = 0


def report(stage, **info):
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({'stage':stage, 'peak_RSS_KiB':rss, **info}),file=sys.stderr,flush=True)


def buckets(n, block):
    global sequence
    sequence += 1
    expected = (n+block-1)//block
    for ordinal,rows in enumerate(raw_buckets(n,block),1):
        yield rows
        if ordinal % 8 == 0 or ordinal == expected:
            report('row_batches',stream=sequence,complete=ordinal,total=expected)


def solve(path,rhs):
    report('solve_begin',rule=path.name)
    result=raw_solve(path,rhs)
    report('solve_end',rule=path.name)
    return result


def sample_check(ref,m,n):
    report('direct_row_check_begin',grid=[m,n])
    checks=raw_check(ref,m,n)
    report('direct_row_check_end',checks=checks)
    return checks


route.batches=buckets
route.solve_from_file=solve
route.horizontal_wake.verify_sample=sample_check
route.main()
