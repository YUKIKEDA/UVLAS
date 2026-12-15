"""Static row 6079: shared ideal-geometry/frozen-operation bounds."""
from collections import defaultdict
from hashlib import file_digest, sha256
import json
import math
from pathlib import Path
import sys
from time import monotonic

from flint import arb
import numpy as np

import certify_phase as phase
from eight_bridge import exact_complex
from group_age_bound import box, interval_gap
import horizontal_wake
from roundoff_bridge import Q48_SHA
from static_box_bound import (
    Bound, ROW_BUDGET, audit_frozen_primitives, exact_geometry, summarize_group, upper,
)

ROW = 6079
M, N = 32, 128


def out(x):
    return str(x.upper())


def key_for(mode, column, side, geom):
    wing, index = divmod(column, M * N)
    chord, span = divmod(index, N)
    branch = side, geom["branch"], geom["direction"]
    if mode == "tile4x16":
        return wing, chord // 4, span // 16, *branch

    def scale(value):
        # This number chooses the partition only. It is not used as a bound.
        return math.frexp(float(abs(value).lower()))[1]

    return (*branch, scale(geom["r2"]), scale(geom["length"]), scale(geom["denom"]))


def certify_groups(geom_rows, mode):
    start = monotonic()
    group_map = defaultdict(list)
    for ordinal, (col, side, geometry, _) in enumerate(geom_rows):
        group_map[key_for(mode, col, side, geometry)].append(ordinal)
    setup = monotonic()
    edge_errors = {}
    initial_failures = 0
    split_attempts = 0
    split_failures = defaultdict(int)
    group_histogram = defaultdict(int)
    successful_groups = 0
    min_line_lower = None
    min_end_lower = None

    def proof(indexes, initial):
        nonlocal initial_failures, split_attempts, successful_groups, min_line_lower, min_end_lower
        try:
            shared = summarize_group([(geom_rows[i][2], geom_rows[i][3]) for i in indexes])
        except ValueError as error:
            if len(indexes) == 1:
                i = indexes[0]
                col, edge, _, _ = geom_rows[i]
                raise ValueError(
                    f"Single edge could not be certified at raw row/column/edge {ROW}/{col}/{edge}"
                ) from error
            middle = len(indexes) // 2
            # Preserve scale similarity within recursively refined subsets.
            ranked = sorted(indexes, key=lambda i: geom_rows[i][2]["r2"].lower())
            initial_failures += int(initial)
            split_attempts += 1
            split_failures[str(error)] += 1
            proof(ranked[:middle], False)
            proof(ranked[middle:], False)
            return

        for i in indexes:
            edge_errors[i] = shared["coefficient_error"], shared["magnitude"]
        successful_groups += 1
        group_histogram[len(indexes)] += 1
        line = shared["line_distance_lower"]
        end = shared["endpoint_distance_lower"]
        min_line_lower = line if min_line_lower is None else min(min_line_lower, line)
        min_end_lower = end if min_end_lower is None else min(min_end_lower, end)

    for indexes in group_map.values():
        proof(indexes, True)
    proof_done = monotonic()
    if len(edge_errors) != 4 * 8192 or min_line_lower is None or min_end_lower is None:
        raise ValueError("Lost a directed face edge")

    columns = []
    for col in range(8192):
        estimate = Bound(arb(0), arb(0))
        for side in range(4):
            error, magnitude = edge_errors[4*col+side]
            estimate = estimate.add(Bound(arb(0, magnitude), error))
        columns.append(estimate.error)
    end = monotonic()
    return columns, dict(
        initial_group_count=len(group_map), initial_group_failures=initial_failures,
        additional_subdivisions=split_attempts, proved_group_count=successful_groups,
        subdivision_reasons=split_failures,
        proved_group_size_histogram=group_histogram,
        min_line_distance_m=str(min_line_lower), min_end_distance_m=str(min_end_lower),
        group_assignment_seconds=setup-start, common_propagation_seconds=proof_done-setup,
        column_assembly_seconds=end-proof_done,
    )


def pack(columns, near, te):
    return dict(
        static_total_l1_upper=out(sum(columns)),
        static_near_l1_upper=out(sum(v for i,v in enumerate(columns) if near[i])),
        static_far_l1_upper=out(sum(v for i,v in enumerate(columns) if not near[i])),
        static_under_release_l1_upper=out(sum(columns[j] for j in te)),
        budget_fraction_upper=out(sum(columns)/ROW_BUDGET),
        biggest_columns=[
            dict(column=j,upper=out(columns[j]))
            for j in sorted(range(len(columns)),key=lambda i: columns[i],reverse=True)[:12]
        ],
    )


def main(repo, archive):
    start = monotonic()
    with archive.open("rb") as raw:
        if file_digest(raw,"sha256").hexdigest()!=Q48_SHA:
            raise ValueError("Original Gauss48 matrix content changed")
    saved=np.load(archive,allow_pickle=False,mmap_mode="r")
    matrix_at=monotonic()
    _, closed, strips, points=phase.geometry(M,N)
    ref,_=horizontal_wake.load_inputs(repo)
    wings,q,normals,_,panels=ref.received_context(0,M,N)
    actual=q[ROW:ROW+1]
    if not np.array_equal(normals[ROW],(0,0,1)):
        raise ValueError("Expected horizontal normal")
    te=[j for j,_,_ in strips]
    static=ref.ring_projection(actual,normals[ROW:ROW+1],panels,0)[0]
    assembled=static.astype(np.complex128)
    boundaries=ref.subdivide(ref.age_partition(q,wings),4)
    assembled[te]+=horizontal_wake.reduce_wake(ref)(
        actual,normals[ROW:ROW+1],wings,0,boundaries,48)[0]
    if not np.array_equal(assembled.view(np.uint64),saved[ROW].view(np.uint64)):
        raise ValueError("Replayed original row did not match its archive")
    replay_at=monotonic()

    geom_rows=[]
    for col, face in enumerate(closed):
        for side in range(4):
            first, last=side,(side+1)%4
            geom=exact_geometry(points[ROW],face[first],face[last])
            stored=dict(q=actual[0],a=panels[col][first],b=panels[col][last])
            geom_rows.append((col,side,geom,stored))

    q_box=box([points[ROW]])
    near=[]
    for face in closed:
        r=box(face)
        near.append(not any(interval_gap(q_box,r,d)>arb(1)/4 for d in range(3)))

    geometry_at=monotonic()
    summaries={}
    grouped=[]
    for kind in ("tile4x16","distance_branch"):
        cols,summary=certify_groups(geom_rows,kind)
        grouped.append(cols)
        summary.update(pack(cols,near,te))
        summaries[kind]=summary
    groups_at=monotonic()

    # Independent static reference for all columns. The frozen dynamic term
    # above was replayed only to recover the bits of the complete stored row.
    direct=[]
    omitted=0
    missing = [0] * len(grouped)
    for j,face in enumerate(closed):
        s=sum(phase.project(points[ROW],a,b) for a,b in phase.edges(face))
        error=abs(s-exact_complex(static[j]))
        direct.append(error.upper())
        omitted+=int(error.lower()>0)
        for k,candidate in enumerate(grouped):
            missing[k] += int(not candidate[j]>=error.upper())
    if any(missing):
        raise ValueError(f"Shared bounds missed some independent columns: {missing}")
    direct_at=monotonic()
    audited=defaultdict(int)
    for side in range(4):
        check=audit_frozen_primitives(actual,panels[:,side],panels[:,(side+1)%4])
        for k,v in check.items():
            audited[k]+=v
    audit_at=monotonic()
    if omitted == 0:
        raise ValueError("Omitted static rounding was not falsified")
    out_data=dict(
        raw_row=ROW, row_sha256=sha256(saved[ROW].astype("<c16",copy=False).tobytes()).hexdigest(),
        static_columns=len(static), static_near_columns=sum(near),
        static_far_columns=len(near)-sum(near), static_release_columns=len(te),
        reproduced_saved_coefficients=len(assembled), directed_geometry_edge_count=len(geom_rows),
        independent_static=pack(direct,near,te),
        all_roundoff_omission_disproved_coefficients=omitted,
        shared_groups=summaries, frozen_primitive_audits=audited,
        seconds=dict(matrix_hash=matrix_at-start, geometry_and_replay=replay_at-matrix_at,
                     classify_relative_geometry=geometry_at-replay_at, group_methods=groups_at-geometry_at,
                     direct_static_arb=direct_at-groups_at, frozen_primitive_audit=audit_at-direct_at),
    )
    print(json.dumps(out_data,indent=2))


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
