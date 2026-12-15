"""Independently match the even-observable route to the previous M32 certificate."""
import argparse
import json
from pathlib import Path

from scipy.linalg import lu_factor,lu_solve

import certify_dihedral as geometry
import combine_positive as bound
import even_solver as even
import one_observation as obs
import positive_observations as observe

BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")


def main(repo,full,pilot):
    left,right=even.ids(32,128)
    observe.SIZE=8192
    data=geometry.geometry(repo,32,128)
    b,l,*_=even.finite_shape(data,left,right)
    p=bound.read(pilot)
    owner=bound.read(full/"ideal/archive.json")
    if p["case"]!=owner["case"] or p["full_archive_sha256"]!=owner["raw_sha256"]:
        raise ValueError("M32 tail pilot does not own the same original matrix")
    raw=observe.raw(full/"ideal/q-positive-48.npy",owner["raw_sha256"])
    matrix,fold=even.fill(even.EvenMatrix(raw,left,right,True))
    lu=lu_factor(matrix,overwrite_a=True,check_finite=False)
    x=lu_solve(lu,even.centers(b),check_finite=False)
    z=lu_solve(lu,even.centers(l),trans=1,check_finite=False)
    del raw,matrix,lu
    receipt=p["receipt"]
    if obs.identity(x,z)!=receipt["primal_and_dual_sha256"]:
        raise ValueError("Same-even M32 candidate changed")
    archive=bound.read(full/"proof-ideal/summary.json")
    delta=(bound.upper(archive["operator_delta_upper"])+fold).upper()
    k=bound.upper(receipt["archive_inverse_bound"])
    half=obs.signed_tail(data,left,right,x,z,k,delta,receipt["record"])
    all_rows=bound.read(repo/BASE/"dihedral-infinite-mixed-v1/high-m32n128.json")
    old=next(o for o in all_rows["observations"] if o["wing_quantity"]=="tail_My" and o["drive"]=="main-pitch")
    head=abs(bound.complex_ball(half["center"])-bound.complex_ball(old["center"]))
    width=(bound.upper(half["radius"])+bound.upper(old["radius"])).upper()
    if not head.upper()<width:
        raise ValueError("Even M32 semi-infinite disk differs from independent full-row result")
    print(json.dumps(dict(case=owner["case"],original_archive_sha256=owner["raw_sha256"],
                          earlier_full_original=old,even_observation=half,
                          center_gap_upper=str(head.upper()),radius_sum_upper=str(width)),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("full",type=Path)
    p.add_argument("even_probe",type=Path)
    a=p.parse_args()
    main(a.repo,a.full,a.even_probe)
