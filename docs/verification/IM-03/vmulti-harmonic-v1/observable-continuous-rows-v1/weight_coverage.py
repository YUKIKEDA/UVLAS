"""Minimal row sets for absolute mass of the exact stored approximate dual."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean

from flint import arb
import numpy as np

from observation_rows import M,N,Topology,exact,phase,powers,preflight,select


def square(value):
    real,imag=map(Fraction,(float(value.real),float(value.imag)))
    return real**2+imag**2


def ordered(indices,z):
    return sorted(map(int,indices),key=lambda i:(-square(z[i]),i))


def cutoff(order,z,numer):
    terms=[abs(exact(z[j])) for j in order]
    total=sum(terms)
    if not total>0:
        raise ValueError('Zero dual weight')
    threshold=total*numer/10
    current=arb(0)
    for k,value in enumerate(terms,1):
        already=current
        current+=value
        if current.lower()>=threshold.upper():
            if not already.upper()<threshold.lower():
                raise ValueError('Insufficient precision to prove minimal row count')
            return dict(minimal_rows=k,previous_fraction_upper=str((already/total).upper()),
                        achieved_fraction_lower=str((current/total).lower()))
    raise ValueError('Target weight was not reached')


def members_hash(indices):
    return sha256(np.asarray(indices,dtype='<u4').tobytes()).hexdigest()


def wing_counts(indices):
    return [sum(i<M*N for i in indices),sum(i>=M*N for i in indices)]


def coverage(x,z):
    select(x,z)
    left=np.arange(2*M*N).reshape(-1,N)[:,:N//2].ravel()
    orbit_order=ordered(left,z)
    original_order=ordered(range(2*M*N),z)
    result=[]
    for numerator in (5,9):
        paired=cutoff(orbit_order,z,numerator)
        plain=cutoff(original_order,z,numerator)
        k=paired['minimal_rows']
        selected=orbit_order[:k]
        if not 2*k-1<=plain['minimal_rows']<=2*k:
            raise ValueError('The exact direct and mirrored counts disagree')
        result.append(dict(target_fraction=f'{numerator}/10',unpaired_original=plain,mirror_representatives=paired,
                           original_rows_evaluated_via_pairs=2*k,
                           ordered_representative_rows_sha256=members_hash(selected),
                           representative_rows_by_main_and_tail=wing_counts(selected),
                           static_unique_edge_evaluations=k*2*((M+1)*N+M*(N+1)),
                           individual_moving_edge_integrals=k*2*(2*N+1),
                           reconstructed_original_coefficients=2*k*(2*M*N)))
    return result,orbit_order


def scale_cost(weights,order,prior,x,z):
    _,closed,segments,points=phase.geometry(M,N)
    topology=Topology(M,N,closed,segments)
    if prior['selection']['vector_bytes_sha256']!=powers(x,z):
        raise ValueError('Timing calibration belongs to a different candidate')
    limits=[0]+[r['mirror_representatives']['minimal_rows'] for r in weights]
    groups=[]
    for stage,(lo,hi) in enumerate(zip(limits[:-1],limits[1:],strict=True)):
        for wing in (0,1):
            members=[j for j in order[lo:hi] if int(j>=M*N)==wing]
            if not members:
                continue
            sample=[members[len(members)//4],members[3*len(members)//4]]
            checks=preflight(topology,points,sample)
            groups.append(dict(stage=stage,wing=wing,covered_rows=len(members),selected_probes=checks))
    all_seconds=[r['shared_assembly_and_four_direct_controls_seconds'] for r in prior['assembly']]
    estimates=[]
    for stage,record in enumerate(weights):
        n=record['mirror_representatives']['minimal_rows']
        forecast=sum(g['covered_rows']*mean(t['linear_forecast_seconds'] for t in g['selected_probes'])
                     for g in groups if g['stage']<=stage)
        estimates.append(dict(target_fraction=record['target_fraction'],
                              prior_two_full_rows_scale_seconds=[n*min(all_seconds),n*max(all_seconds)],
                              stratified_preflight_scale_seconds=forecast))
    return dict(groups=groups,estimates=estimates,
                limitation='Sample-based extrapolation for strict row evaluation only; neither a wall-clock bound '
                           'nor a validated phase / inverse sensitivity budget.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('vectors',type=Path)
    parser.add_argument('--cost-from',type=Path)
    args=parser.parse_args()
    with np.load(args.vectors,allow_pickle=False) as data:
        x,z=data['x'],data['z']
    weights,order=coverage(x,z)
    result=dict(vector_bytes_sha256=powers(x,z),weight_scope='Absolute mass of the exact binary approximate dual, not the unknown exact dual.',
                sets=weights)
    if args.cost_from is not None:
        prior=json.loads(args.cost_from.read_bytes())
        result['cost']=scale_cost(weights,order,prior,x,z)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
