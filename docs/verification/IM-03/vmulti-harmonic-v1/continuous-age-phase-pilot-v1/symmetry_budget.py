"""Count reflection orbits and bound dimensions of dense certificate work."""
import argparse
import json
from pathlib import Path
import os

from flint import acb_mat, acb, arb, ctx


def budget(m,n):
    rows=2*m*n
    wake=2*n
    even=rows//2
    return dict(case=[0,m,n],all_rows=rows,closed_pairs=rows**2,closed_reflection_orbits=rows**2//2,
                age_pairs=rows*wake,age_reflection_orbits=rows*wake//2,even_rows=even,
                dense_inverse_defect_complex_products=rows**3,
                even_inverse_defect_complex_products=even**3,
                dense_complex128_bytes_each=rows**2*16,even_complex128_bytes_each=even**2*16)


def explicit_small():
    m,n=2,8
    rows=2*m*n
    mirror=lambda j: j//n*n+n-1-j%n
    wake=[((w+1)*m-1)*n+s for w in range(2) for s in range(n)]
    case=budget(m,n)
    for source,expected in ((range(rows),case['closed_reflection_orbits']),
                            (wake,case['age_reflection_orbits'])):
        classes={min((i,j),(mirror(i),mirror(j))) for i in range(rows) for j in source}
        if len(classes)!=expected:
            raise ValueError('Reflection orbit count differs')


def rss():
    return int(Path('/proc/self/statm').read_text().split()[1])*os.sysconf('SC_PAGE_SIZE')


def allocation():
    ctx.prec=96
    side=512
    before=rss()
    matrix=acb_mat(side,side)
    value=acb(arb.pi(),arb(1)/3)
    for i in range(side):
        for j in range(side):
            matrix[i,j]=value
    after=rss()
    return dict(sample_rows=side, allocated_cells=side**2, rss_before_bytes=before,
                rss_after_bytes=after, measured_increment_bytes=after-before,
                increment_per_cell_bytes=(after-before)/side**2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--allocation-sample',action='store_true')
    args=parser.parse_args()
    explicit_small()
    report=dict(cases=[budget(m,128) for m in (16,32,64)], explicit_small_orbit_count=True)
    if args.allocation_sample:
        report['allocation_sample']=allocation()
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
