"""Measured complete selected rows with near/far continuous age enclosures."""
import argparse
from hashlib import file_digest,sha256
import json
from pathlib import Path
import resource
import sys
from time import monotonic

from flint import acb,arb
import numpy as np

import certify_phase as phase
from closed_edge_reuse import Counters,Topology,shared_row
from group_age_bound import at_center,box,group_data,interval_gap


M,N=32,128
Q48_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'
ROWS=(7845,3756,0,1983,4095,4096,6079,8127)
ORDERS=(8,12,16,24)
TARGET=arb('1e-9')
ROW_BUDGET=arb('7.18475e-5')
FOUR_PI=4*arb.pi()


def exact_binary(value):
    return acb(arb(float(value.real)),arb(float(value.imag)))


def up(value):
    return str(value.upper())


def read_matrix(path):
    with path.open('rb') as f:
        if file_digest(f,'sha256').hexdigest()!=Q48_SHA:
            raise ValueError('Different saved Q48 matrix')
    saved=np.load(path,mmap_mode='r',allow_pickle=False)
    if saved.shape!=(8192,8192) or saved.dtype!=np.complex128:
        raise ValueError('Wrong stored matrix shape')
    return saved


def finite_age_nodes(ages,order):
    z=[arb.legendre_p_root(order,j,weight=True) for j in range(order)]
    if not all(-1<x<1 and w>0 for x,w in z):
        raise ValueError('No directed mathematical Gauss rule')
    nodes=[]
    for a,b in zip(ages[:-1],ages[1:],strict=True):
        mid,half=(a+b)/2,(b-a)/2
        for x,w in z:
            t=mid+half*x
            value=half*w*(-phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*t).exp())
            nodes.append((phase.U*t,value.real,value.imag))
    return nodes


def certified_rule(q,strips,ages):
    group=group_data([q],strips)
    if not (group[2]>0 or group[3]>0):
        return None
    panels=[]
    for a,b in zip(ages[:-1],ages[1:],strict=True):
        h=(b-a)/2
        data=at_center(group,(a+b)/2,factor_roots=True)
        if data is None:
            return None
        _,radius,bound=data
        ratio=(h/radius).upper()
        if not ratio<1:
            return None
        panels.append(((4*h*bound/(1-ratio)).upper(),ratio))
    for n in ORDERS:
        error=sum(m*ratio**(2*n) for m,ratio in panels).upper()
        if error<=TARGET:
            return n,error
    return None


def release_integral(q,a,b,nodes):
    x0,x1=q[0]-a[0],q[0]-b[0]
    y0,y1=q[1]-a[1],q[1]-b[1]
    z=q[2]-a[2]
    z2=z*z
    rperp0,rperp1=y0*y0+z2,y1*y1+z2
    dot_yz=y0*y1+z2
    cross=x0*y1-x1*y0
    slope=y0-y1
    real,imag=arb(0),arb(0)
    for shift,re,im in nodes:
        u,v=x0-shift,x1-shift
        r=(u*u+rperp0).sqrt()
        s=(v*v+rperp1).sqrt()
        mag=r*s
        value=(cross+shift*slope)*(r+s)/(mag*(mag+u*v+dot_yz))
        real+=re*value
        imag+=im*value
    return acb(real,imag)/FOUR_PI


def longitudinal_integral(q,a,nodes):
    dx,dy,dz=phase.sub(q,a)
    tail=dx-phase.LENGTH
    perpendicular=dy*dy+dz*dz
    off=(tail*tail+perpendicular).sqrt()
    real,imag=arb(0),arb(0)
    for shift,re,im in nodes:
        head=dx-shift
        near=(head*head+perpendicular).sqrt()
        mag=near*off
        value=(phase.LENGTH-shift)*dy*(near+off)/(mag*(mag+head*tail+perpendicular))
        real+=re*value
        imag+=im*value
    return acb(real,imag)/FOUR_PI


def span_blocks(releases):
    return [(w,start,releases[w*N+start:w*N+start+16])
            for w in (0,1) for start in range(0,N,16)]


def finite_geometry(repo):
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    wings,q,_,_,_=ref.received_context(0,M,N)
    ages=[arb(float(v)) for v in ref.subdivide(ref.age_partition(q,wings),4)]
    ages[-1]=phase.TERMINAL
    if len(ages)!=165 or not all(a<b for a,b in zip(ages[:-1],ages[1:],strict=True)):
        raise ValueError('Different mathematical age-grid parent')
    return ages


def reference_controls(q,age,strip,rule_nodes):
    a,b=strip
    for shift,_,_ in (rule_nodes[0],rule_nodes[len(rule_nodes)//2]):
        left,right=phase.shift_x(a,shift),phase.shift_x(b,shift)
        whole=phase.project(q,left,right)
        long=phase.project(q,left,phase.shift_x(a,phase.LENGTH))
        one=[(shift,arb(1),arb(0))]
        if not ((whole-release_integral(q,a,b,one)).contains(0)
                and (long-longitudinal_integral(q,a,one)).contains(0)):
            raise ValueError(f'Optimized real node formula differed at {age}')


def row_result(i,matrix,prior,topology,closed,points,release,terminals,ages,scheme,boxes):
    start=monotonic()
    q=points[i]
    qbox=box([q])
    near=[]
    far=[]
    summaries=[]
    for wing,first,block in span_blocks(release):
        result=certified_rule(q,[(a,b) for _,a,b in block],ages)
        if result is None:
            near.extend(block)
        else:
            n,error=result
            far.append((wing,first,block,n,error))
        summaries.append(dict(source_wing=wing,first_span=first,gauss_order=result[0] if result else None,
                              uniform_truncation_range=up(result[1]) if result else None))
    classified_at=monotonic()
    counts=Counters()
    es,wake,_=shared_row(topology,q,counts,[j for j,_,_ in near])
    near_at=monotonic()
    stationary=0
    for j,edge in enumerate(topology.edges):
        if j not in es:
            es[j]=phase.project(q,*edge)
            stationary+=1
    static_at=monotonic()
    errors={}
    longitudinal={}
    work=0
    term=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    for wing,first,block,n,error in far:
        nodes=scheme[n]
        for j,(column,l,r) in enumerate(block):
            keys=(wing,n,first+j),(wing,n,first+j+1)
            for key,node in zip(keys,(l,r),strict=True):
                if key not in longitudinal:
                    longitudinal[key]=longitudinal_integral(q,node,nodes)
                    work+=len(nodes)
            closing_edge,sign=terminals[column]
            wake[column]=(release_integral(q,l,r,nodes)+longitudinal[keys[1]]-longitudinal[keys[0]]
                          +term*sign*es[closing_edge])
            work+=len(nodes)
            errors[column]=error
    verified_age_columns={j for j,_,_ in release}
    if set(wake)!=verified_age_columns or len(wake)!=2*N:
        raise ValueError('Missing age column in direct row proof')
    far_at=monotonic()
    broken_control=dict()
    controls=[]
    for candidates in (near,[u for _,_,b,_,_ in far for u in b]):
        if not candidates:
            continue
        for ix in (0,len(candidates)//2):
            j,a,b=candidates[ix]
            truth=phase.age_coefficient(q,a,b)
            difference=abs(wake[j]-truth)
            tolerance=errors.get(j,arb(0))
            if not difference.lower()<=tolerance:
                raise ValueError('Sample independent continuous fallback did not overlap')
            controls.append(dict(column=j,independent_difference_lower=str(difference.lower()),
                                 analytic_remainder_upper=up(tolerance)))
            if tolerance>0 and difference.lower()>0:
                broken_control[str(j)]='Omitted far Gauss remainder rejected by independent continuous integral'
    counts_by_part={key:0 for key in ('static_near','static_far','age_near_direct','age_far_certified')}
    sums={name:arb(0) for name in counts_by_part}
    whole=arb(0)
    largest=arb(0)
    for j,owner in enumerate(topology.faces):
        static=sum(sign*es[k] for k,sign in owner)
        if j in wake:
            part='age_far_certified' if j in errors else 'age_near_direct'
        else:
            far_static=any(interval_gap(qbox,boxes[j],d)>arb(1)/4 for d in range(3))
            part='static_far' if far_static else 'static_near'
        a=static+wake.get(j,0)
        difference=(abs(a-exact_binary(matrix[i,j]))+errors.get(j,0)).upper()
        if not difference.is_finite():
            raise ValueError('A coefficient error did not have a finite enclosure')
        largest=max(largest,difference)
        sums[part]+=difference
        counts_by_part[part]+=1
        whole+=difference
    if sum(counts_by_part.values())!=2*M*N:
        raise ValueError('Incomplete original row')
    owner_sha=sha256(matrix[i].astype('<c16',copy=False).tobytes()).hexdigest()
    prior_upper=None
    if i in prior:
        if owner_sha!=prior[i]['archive_row_sha256']:
            raise ValueError('Changed raw owner row')
        prior_upper=prior[i]['delta_row_l1_upper']
    return dict(row=i,row_sha256=owner_sha,static_unique_edges=stationary+counts.closed,
                near_counts=vars(counts),far_edge_node_evaluations=work,partition=summaries,
                counts=counts_by_part,part_l1_upper={k:up(v) for k,v in sums.items()},
                full_row_l1_upper=up(whole),largest_entry_error_upper=up(largest),
                sufficient_row_budget_fraction_upper=up(whole/ROW_BUDGET),
                prior_independent_full_row_upper=prior_upper,
                direct_continuous_samples=controls,far_omission_negative_samples=broken_control,
                classification_seconds=classified_at-start,near_direct_seconds=near_at-classified_at,
                static_seconds=static_at-near_at,far_finite_seconds=far_at-static_at,
                total_row_seconds=monotonic()-start)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    parser.add_argument('matrix',type=Path)
    parser.add_argument('receipts',type=Path)
    parser.add_argument('mode',choices=('pilot','eight'))
    args=parser.parse_args()
    started=monotonic()
    matrix=read_matrix(args.matrix)
    base=args.repo/'docs/verification/IM-03/vmulti-harmonic-v1'
    prev=json.loads((base/'observable-continuous-rows-v1/rows.json').read_bytes())
    prior={r['row']:r for r in prev['rows']}
    _,closed,release,points=phase.geometry(M,N)
    topology=Topology(M,N,closed,release)
    term={j:(k,sign) for j,k,sign in topology.terminals}
    boxes=[box(c) for c in closed]
    ages=finite_geometry(args.repo)
    rules={n:finite_age_nodes(ages,n) for n in ORDERS}
    reference_controls(points[7845],164,release[37][1:],rules[12])
    reference_controls(points[7845],164,release[N+37][1:],rules[12])
    prep_seconds=monotonic()-started
    args.receipts.mkdir(exist_ok=True)
    results=[]
    selections=ROWS[:1] if args.mode=='pilot' else ROWS
    for i in selections:
        file=args.receipts/f'row-{i}.json'
        if file.exists():
            saved=json.loads(file.read_bytes())
        else:
            saved=row_result(i,matrix,prior,topology,closed,points,release,term,ages,rules,boxes)
            pending=file.with_suffix('.pending.json')
            pending.write_text(json.dumps(saved,indent=2)+'\n')
            pending.replace(file)
            print(f'Covered original row {i} in {saved["total_row_seconds"]:.2f}s',file=sys.stderr,flush=True)
        results.append(saved)
    if not all(sum(r['counts'].values())==8192 for r in results):
        raise ValueError('An original row was not checked at every source column')
    print(json.dumps(dict(scope='Selected original rows only; no complete continuous operator guarantee.',
                          matrix_sha256=Q48_SHA,grid=[0,M,N],known_sufficient_row_budget_m_inverse='7.18475e-5',
                          setup_seconds=prep_seconds,rows=results,row_count=len(results),
                          peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
                     indent=2,allow_nan=False))


if __name__=='__main__':
    main()
