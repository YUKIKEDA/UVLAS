"""Subdivide two unresolved receiver/strip boxes, without evaluating any large kernel."""
import json
from pathlib import Path
import sys
from time import monotonic

from flint import arb
import certify_phase as phase

from geometry_probe import combine,group_fixed_rule,M,N
from group_age_bound import box


def block_rows(points,wing,chord,width,dc,ds):
    return box([points[(wing*M+j)*N+k] for j in range(chord,chord+dc) for k in range(width,width+ds)])


def strip_data(release,wing,width,ds):
    strips=[(a,b) for _,a,b in release[wing*N+width:wing*N+width+ds]]
    lengths=[phase.dot(phase.sub(b,a),phase.sub(b,a)).sqrt().upper() for a,b in strips]
    return box([p for ab in strips for p in ab]),max(lengths)


def refine(ages,points,release,receiver,source,shape):
    wing,chord,span=receiver
    source_wing,source_span=source
    dc,dr,dt=shape
    # The four original chord stations and sixteen strips/span positions are split exactly.
    r=[block_rows(points,wing,k,j,dc,dr) for k in range(chord,chord+4,dc) for j in range(span,span+16,dr)]
    s=[strip_data(release,source_wing,j,dt) for j in range(source_span,source_span+16,dt)]
    child_size=dc*dr*dt
    out={'child_shape':shape,'child_groups':len(r)*len(s),'coefficients_in_each_child':child_size}
    for roots in (False,True):
        results=[group_fixed_rule(combine(rx,sx),ages,factor_roots=roots) for rx in r for sx in s]
        qualified=[v for v in results if 'global_truncation_only_upper' in v]
        worst=max((arb(v['global_truncation_only_upper']).upper() for v in qualified),default=None)
        count=(len(ages)-1)*len(results)
        accepted=sum(v['certified_panels'] for v in results)
        out['factored_roots' if roots else 'half_plane']={
            'groups_with_every_time_panel_bound':len(qualified),
            'coefficients_with_every_time_panel_bound':len(qualified)*child_size,
            'certified_coefficient_time_panel_pairs':accepted*child_size,
            'total_coefficient_time_panel_pairs':count*child_size,
            'worst_complete_remainder_upper':str(worst) if worst is not None else None,
        }
    return out


def main(repo):
    start=monotonic()
    _,_,release,points=phase.geometry(M,N)
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    wings,queries,_,_,_=ref.received_context(0,M,N)
    ages=[arb(float(a)) for a in ref.subdivide(ref.age_partition(queries,wings),4)]
    ages[-1]=phase.TERMINAL
    probes=[]
    for source in ((0,32),(1,32)):
        # Tail chord stations 28..31 and span positions 32..47, the group containing row 7845.
        # Starting release strips cover the opposite leading wing or the tail's own overlapping span.
        receiver=(1,28,32)
        results=[refine(ages,points,release,receiver,source,shape)
                 for shape in ((4,16,16),(2,8,8),(1,4,4),(1,2,2))]
        probes.append(dict(receiver=receiver,source=source,refinement=results))
    print(json.dumps(dict(grid=[0,M,N],fixed_math_Gauss48_panels=len(ages)-1,result=probes,
                          elapsed_seconds=monotonic()-start),indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
