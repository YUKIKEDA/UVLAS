"""Certify all four even observations driven by all four motions."""
from argparse import ArgumentParser
import fcntl
from hashlib import file_digest, sha256
import json
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np
from scipy.linalg import get_lapack_funcs, lu_factor, lu_solve

import certify_dihedral as geometry
import dual_phase
import even_solver as even
import m64_split_inverse as integer_inverse
import positive_observations as observe
import verified_inverse_bound as proof
from combine_positive import upper


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def archive_and_action(archive, action):
    card = read(archive / "archive.json")
    record = read(action / "summary.json")
    raw_name = "q-half-48.npy" if "stored_rows" in card else "q-positive-48.npy"
    file = archive / raw_name
    _, m, n = card["case"]
    count = 2*m*n
    proof_data = (action / "numeric.json").read_bytes()
    if (card["raw_sha256"] != digest(file) or card["raw_sha256"] != record["archive_sha256"]
            or card["case"] != record["case"] or card["core_m"] != record["core_m"]
            or not record["full"] or sha256(proof_data).hexdigest() != record["data_sha256"]
            or record["static_coefficients"] != count**2
            or record["release_coefficients"] != count*2*n):
        raise ValueError("Archive and whole original-action proof differ")
    bound, worst = arb(0), None
    seen = set()
    for row in json.loads(proof_data):
        i, j = row["row"], row["mirror"]
        if (i % n >= n//2 or j != i//n*n+n-1-i%n or i in seen or j in seen
                or row["near_box_columns"]+row["near_individual_columns"] != 2*n):
            raise ValueError("Missing or misplaced original receiving/release row")
        seen.update((i,j))
        for ordinal, static, dynamic in zip((i,j),row["static"],row["dynamic_plus_addition_l1_upper"],
                                             strict=True):
            entry = (upper(static)+upper(dynamic)).upper()
            if entry > bound:
                bound, worst = entry, ordinal
    if (seen != set(range(count)) or worst != record["worst_row"]
            or not bound.overlaps(arb(record["operator_delta_upper"]))):
        raise ValueError("Whole action maximum did not reproduce")
    return card, np.load(file, mmap_mode="r", allow_pickle=False), bound


def columns(matrix, rows, width, transpose=False):
    return [
        [(matrix[j, int(i)]*2 if transpose else matrix[int(i),j]) for i in rows]
        for j in range(width)
    ]


def candidates_and_inverse(view, b, loads, identity, reuse, outfile):
    phase = monotonic()
    array, fold = even.fill(view)
    if reuse is None:
        quantized = proof.quantize(array)
    factor, perm = lu_factor(array, overwrite_a=True, check_finite=False)
    del array
    x=lu_solve((factor,perm),np.column_stack([even.centers(v) for v in b]),check_finite=False)
    z=lu_solve((factor,perm),np.column_stack([even.centers(v) for v in loads]),
               trans=1,check_finite=False)
    if reuse is not None:
        value = read(reuse)
        if (value["archive_sha256"] != identity
                or not arb(value["fold_rounding_l1_upper"]).overlaps(fold)
                or not upper(value["inverse_eta"]) < 1):
            raise ValueError("Previously certified inverse has another owner")
        result = upper(value["archive_inverse_bound"]), upper(value["inverse_eta"])
        print(f"Reused archived inverse, subsequent factor took {monotonic()-phase:.3f}s", flush=True)
    else:
        fn, workspace = get_lapack_funcs(("getri","getri_lwork"),(factor,))
        length, status = workspace(len(perm))
        if status:
            raise ValueError("Inverse workspace unavailable")
        approx, status = fn(factor,perm,lwork=int(length.real*1.01),overwrite_lu=True)
        del factor
        if status:
            raise ValueError("Independent inverse generation failed")
        qinv = proof.quantize(approx)
        del approx
        norm = proof.from_quantized_norm(*qinv).upper()
        defect, cap = integer_inverse.defect(qinv,quantized)
        shift = quantized[0]
        del qinv, quantized
        error = (len(perm)*arb(2)**(-shift)+proof.FLOOR*len(perm)).upper()
        eta = (defect+norm*error).upper()
        if not eta < 1:
            raise ValueError("Even inverse defect too wide")
        result = (norm/(1-eta)).upper(), eta
        outfile.write_text(json.dumps({
            "archive_sha256": identity, "archive_inverse_bound": str(result[0]),
            "fold_rounding_l1_upper": str(fold), "inverse_eta": str(eta),
            "exact_integer_cap": cap, "total_seconds": monotonic()-phase,
        }, indent=2)+"\n")
    return x,z,fold,*result


def main(args):
    card, raw, action = archive_and_action(args.archive,args.proof)
    _,m,n=card["case"]
    left,right=even.ids(m,n)
    half = raw.shape[0] == len(left)
    view=even.EvenMatrix(raw,left,right,not half)
    _,_,_,_,b,l,*_=geometry.geometry(args.repo,m,n)
    b_left,b_right=columns(b,left,4),columns(b,right,4)
    l_left,l_right=columns(l,left,4,True),columns(l,right,4,True)
    for source,target in zip(b_left+l_left,b_right+l_right,strict=True):
        if any(not (a-b).contains(0) for a,b in zip(source,target,strict=True)):
            raise ValueError("Non-even drive or observation")
    if not half:
        archive_symmetry=even.mirrored_full_defect(raw,left,right)
        action=(action+archive_symmetry).upper()
    args.out.mkdir(parents=True,exist_ok=True)
    proof.binary64_environment()
    x,z,fold,k,eta=candidates_and_inverse(
        view,b_left,l_left,card["raw_sha256"],args.reuse_inverse,args.out/"inverse.json")
    delta=(action+fold).upper()
    if not k*delta<1:
        raise ValueError("No certified even continuous inverse")
    kc=(k/(1-k*delta)).upper()
    px,dz,xx,zz=[],[],[],[]
    for d in range(4):
        px.append([a-v for a,v in zip(b_left[d],dual_phase.bounded_product(view,x[:,d]),strict=True)])
        dz.append([a-v for a,v in zip(l_left[d],dual_phase.bounded_product(view,z[:,d],True),strict=True)])
        xx.append(list(map(observe.ez,x[:,d])))
        zz.append(list(map(observe.ez,z[:,d])))
        print(f"bounded both residuals for column {d}",flush=True)
    observed=[]
    for obs in range(4):
        znorm=observe.l1(zz[obs])
        adj=(observe.l1(dz[obs])+delta*znorm).upper()
        for d in range(4):
            xnorm=observe.bounds(xx[d])
            pr=(observe.bounds(px[d])+delta*xnorm).upper()
            predicted=sum(a*v for a,v in zip(l_left[obs],xx[d],strict=True))
            correction=sum(a*v for a,v in zip(zz[obs],px[d],strict=True))
            center=predicted+correction
            radius=(delta*xnorm*znorm+kc*pr*adj).upper()
            observed.append({
                "wing_quantity":observe.LABELS[obs],"drive":observe.DRIVES[d],
                "center":observe.rz(center),"absolute_radius":str(radius),
                "continuous_original_primal_inf":str(pr),"continuous_original_dual_l1":str(adj),
            })
    np.savez(args.out/"even_state.npz",primal=x,dual=z)
    (args.out/"observations.json").write_text(json.dumps({
        "case":card["case"],"core_m":card["core_m"],"archive_sha256":card["raw_sha256"],
        "original_rows":len(left)*2,"fold_rounding_l1_upper":str(fold),
        "even_continuous_inverse_upper":str(kc),"even_frozen_inverse_eta_upper":str(eta),
        "continuous_even_operator_delta":str(delta),"observations":observed,
    },indent=2)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("repo","archive","proof","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--reuse-inverse",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out / "solve.lock").open("wb") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        result = args.out / "observations.json"
        if result.exists():
            prior=read(result)
            archive=read(args.archive / "archive.json")
            if (prior["archive_sha256"]!=archive["raw_sha256"] or prior["case"]!=archive["case"]
                    or prior["core_m"]!=archive["core_m"] or len(prior["observations"])!=16):
                raise ValueError("Existing positive four-drive result has another owner")
            print("Reused the completed four-drive observation certificate",flush=True)
        else:
            main(args)
