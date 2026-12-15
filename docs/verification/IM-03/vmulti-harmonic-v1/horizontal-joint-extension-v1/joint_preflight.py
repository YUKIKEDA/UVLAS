"""Verify a file-backed all-original-row route without running the large solve."""
import argparse
import json
from pathlib import Path
import resource
import shutil
import time

import numpy as np

import horizontal_wake
import refine_grid as grid


def ratio(actual, expected, axis=None):
    magnitude = np.linalg.norm(expected, axis=axis)
    if np.any(magnitude <= 0):
        raise ValueError('Comparison scale must be positive')
    return np.linalg.norm(actual-expected, axis=axis)/magnitude


def close(actual, expected, axis=None):
    worst = float(np.max(ratio(actual, expected, axis)))
    if not worst < grid.CAP:
        raise ValueError(f'Independent comparison failed: {worst}')
    return worst


def batches(n, block):
    for first in range(0, n, block):
        yield slice(first, min(first+block,n))


def matrices_on_disk(ref, context, ages, scratch, block):
    wings, points, normals, _, panels = context
    n = len(points)
    span = wings[0].shape[1]-1
    main_te, tail_te = slice(n//2-span,n//2), slice(n-span,n)
    wake = horizontal_wake.reduce_wake(ref)
    paths = [scratch/f'gauss-{order}.npy' for order,_ in grid.RULES]
    matrices = [np.lib.format.open_memmap(p, mode='w+',dtype=np.complex128,shape=(n,n))
                for p in paths]
    rules = [(order, ref.subdivide(ages,pieces)) for order,pieces in grid.RULES]
    for rows in batches(n,block):
        q,norm = points[rows],normals[rows]
        common = ref.ring_projection(q,norm,panels,0)
        for matrix, (order,subdivision) in zip(matrices,rules,strict=True):
            part = wake(q,norm,wings,0,subdivision,order)
            matrix[rows] = common
            matrix[rows,main_te] += part[:,:span]
            matrix[rows,tail_te] += part[:,span:]
            if not np.isfinite(matrix[rows]).all():
                raise ValueError('Invalid original row')
    for matrix in matrices:
        matrix.flush()
    del matrix
    matrices.clear()
    return paths


def solve_from_file(path, rhs):
    # Limit the solve to a single open input matrix. Its contents stay read-only.
    matrix = np.load(path,mmap_mode='r',allow_pickle=False)
    return np.linalg.solve(matrix,rhs)


def multiply_rows(path, rhs, gamma, block):
    matrix = np.load(path,mmap_mode='r',allow_pickle=False)
    actual = np.empty_like(rhs)
    for rows in batches(len(rhs),block):
        actual[rows] = matrix[rows]@gamma
    return actual


def compare_file_rows(paths, block):
    coarse, fine = [np.load(p,mmap_mode='r',allow_pickle=False) for p in paths]
    return max(close(coarse[s],fine[s],axis=1) for s in batches(len(coarse),block))


def relative_residual(path, rhs, gamma, block):
    actual=multiply_rows(path,rhs,gamma,block)
    return ratio(actual,rhs,axis=0).tolist()


def file_route(ref, context, ages, scratch, block, diagnostics=False):
    wings,_,_,rhs,_ = context
    phases={}
    start=time.monotonic()
    paths=matrices_on_disk(ref,context,ages,scratch,block)
    phases['assembly_and_flush_seconds']=time.monotonic()-start
    start=time.monotonic()
    gamma=[solve_from_file(p,rhs) for p in paths]
    phases['sequential_solve_seconds']=time.monotonic()-start
    start=time.monotonic()
    obs=[grid.observations(ref,wings,g) for g in gamma]
    report=dict(
        rows=len(rhs), axis_batches=(len(rhs)+block-1)//block,
        rule_max_coefficient_row_relative=compare_file_rows(paths,block),
        rule_max_gamma_by_rhs_relative=close(gamma[0],gamma[1],axis=0),
        rule_max_observation_relative=close(obs[0],obs[1]),
        original_residual_gauss24=relative_residual(paths[0],rhs,gamma[0],block),
        original_residual_gauss48=relative_residual(paths[1],rhs,gamma[1],block),
        cross_rule_residual_gauss24_on_gauss48=relative_residual(paths[1],rhs,gamma[0],block),
    )
    for field in ('original_residual_gauss24','original_residual_gauss48'):
        if max(report[field]) >= 1e-11:
            raise ValueError('Original residual exceeds existing limit')
    phases['observations_all_rows_checks_seconds']=time.monotonic()-start
    if diagnostics:
        report['phase_times']=phases
    return paths,gamma,obs,report


def controls(ref, frozen, scratch):
    # Block 16 exercises the transitions between multiple blocks on 32 rows.
    block=16
    case=0,2,8
    context=ref.received_context(*case)
    wings,points,normals,rhs,panels=context
    ages=ref.age_partition(points,wings)
    paths,gamma,obs,report=file_route(ref,context,ages,scratch,block)
    # Compare all coefficients and loads against independent direct closed rings.
    direct=grid.assemble(ref,wings,points,normals,panels,ages)
    direct_gamma=[np.linalg.solve(a,rhs) for a in direct]
    report['same_rule_all_direct_rows']=[close(np.load(p,allow_pickle=False,mmap_mode='r'),a,axis=1)
                                         for p,a in zip(paths,direct,strict=True)]
    gd=grid.observations(ref,wings,direct_gamma[1])
    report['same_rule_direct_load_relative']=close(obs[1],gd)
    raw=next(r['loads'] for r in frozen['records'] if tuple(r['case'])==case)
    pair=np.asarray(raw)
    report['frozen_ideal_load_relative']=close(obs[1],pair[...,0]+1j*pair[...,1])
    last_mutant=scratch/'single-last-row-mutant.npy'
    shutil.copyfile(paths[1],last_mutant)
    changed=np.load(last_mutant,mmap_mode='r+',allow_pickle=False)
    row=len(rhs)-1
    column=int(np.argmax(np.abs(gamma[1][:,0])))
    changed[row,column] += 1
    changed.flush()
    del changed
    altered=multiply_rows(last_mutant,rhs,gamma[1],block)
    if close(altered[:-1],multiply_rows(paths[1],rhs,gamma[1],block)[:-1]) != 0:
        raise ValueError('Mutation affected another original row')
    last_residual=float(ratio(altered,rhs,axis=0)[0])
    if last_residual <= 1e-11:
        raise ValueError('The all-row residual failed to see a damaged last row')
    report['single_last_row_mutant_residual_first_rhs']=last_residual
    return report


def target_probe(ref):
    # Prepare the true grid, but evaluate only one receiver for both rules.
    wings,points,normals,_,panels=ref.received_context(0,32,128)
    ages=ref.age_partition(points,wings)
    index=len(points)//2-1
    q,n=points[index:index+1],normals[index:index+1]
    fast=horizontal_wake.reduce_wake(ref)
    base=ref.ring_projection(q,n,panels,0)
    records=[]
    for order,pieces in grid.RULES:
        subdivision=ref.subdivide(ages,pieces)
        direct=ref.additive_wake(q,n,wings,0,subdivision,order)
        paired=fast(q,n,wings,0,subdivision,order)
        records.append(dict(gauss_order=order,nodes=(len(subdivision)-1)*order,
                            direct_relative=close(paired,direct,axis=1)))
    return dict(grid=[0,32,128],original_rows=len(points),receiver_row=index,
                panels=base.shape[1],age_base_panels=len(ages)-1,samples=records)


def full_calculation(ref, scratch):
    # This explicit route is prepared for a later separate run.
    case=0,32,128
    context=ref.received_context(*case)
    wings,points,_,_,_=context
    ages=ref.age_partition(points,wings)
    rows=horizontal_wake.verify_sample(ref,case[1],case[2])
    _,_,observations,checks=file_route(ref,context,ages,scratch,grid.BLOCK,diagnostics=True)
    fine=observations[1]
    return dict(schema='uvlas.vmulti-grid-continuation/1',
                reference_sha256=grid.REFERENCE_SHA,frozen_observations_sha256=grid.FROZEN_SHA,
                case=case,core_radius_m=0,wake_length_m=ref.LENGTH,flows_mps=ref.FLOW.tolist(),
                omega_rad_s=ref.OMEGA,moment_origin_m=ref.ORIGIN.tolist(),
                motions=ref.MOTIONS,quantities=['Fz','My'],age_base_panels=len(ages)-1,
                checks=checks,loads=np.stack((fine.real,fine.imag),axis=-1).tolist(),
                horizontal_reduction_direct_sample=rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    parser.add_argument('scratch',type=Path)
    parser.add_argument('mode',choices=('pilot','probe','full'))
    args=parser.parse_args()
    args.scratch.mkdir(exist_ok=False)
    ref,frozen=grid.load_inputs(args.repo)
    start=time.monotonic()
    if args.mode=='pilot':
        report=controls(ref,frozen,args.scratch)
    elif args.mode=='probe':
        report=target_probe(ref)
    else:
        report=full_calculation(ref,args.scratch)

    report['peak_rss_KiB_linux']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    report['elapsed_seconds']=time.monotonic()-start
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
