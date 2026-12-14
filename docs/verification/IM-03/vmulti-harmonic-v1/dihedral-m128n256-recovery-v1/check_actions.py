"""Independent original complex-ball quadrature at the physical M2/N8 grid."""
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from flint import acb, acb_mat, arb
import numpy as np

import assemble_positive
import dihedral_small as direct
import original_actions as actions
import tail_control

M, N = 2, 8
SIZE = 2*M*N
STATE = None


def independent_row(i):
    points, normals, closed, strips = STATE
    q, normal = points[i], normals[i]
    zero = arb(0)
    finite = [sum(direct.projection(q, normal, a, b, zero)
                  for a, b in actions.phase.edges(face)) for face in closed]
    infinite = finite.copy()
    for index, a, b in strips:
        finite[index] += direct.age_column(q, normal, a, b, zero)
        # Integrate the differential ribbon between the two endpoints,
        # independently of the signed expansion used at the 128 m boundary.
        edge = tail_control.connected(q, normal, a, b, zero)
        term = actions.high_endpoint.leading(q, normal, a, b, arb(256), zero)
        error = actions.high_endpoint.analytic_remainder(
            q, a, b, arb(256), actions.tail_dihedral.distance(a, b))
        infinite[index] = finite[index]+edge+term+acb(arb(0, error), arb(0, error))
    if not all(value.is_finite() for value in finite+infinite):
        raise ValueError("Unresolved independent continuous row")
    return [[actions.observe.rz(x) for x in row] for row in (finite, infinite)]


def generate(repo, target, workers):
    global STATE
    _, points, normals, topo, *_ = actions.geometry.geometry(repo, M, N)
    _, closed, _, _ = actions.phase.geometry(M, N)
    faces = [tuple(direct.shifted(v, i < M*N) for v in f) for i, f in enumerate(closed)]
    STATE = points, normals, faces, topo.release
    target.mkdir(exist_ok=True)
    needed = [i for i in range(SIZE) if not (target/f"row-{i}.json").exists()]
    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
        for i, data in zip(needed, pool.map(independent_row, needed), strict=True):
            actions.recover.publish(target/f"row-{i}.json", dict(row=i, data=data))
            print(f"Reference {i+1}/{SIZE}", file=sys.stderr, flush=True)


def maximum_row(matrix):
    return max(sum(abs(matrix[i, j]) for j in range(matrix.ncols())).upper()
               for i in range(matrix.nrows()))


def check(repo, target, out):
    data = actions.geometry.geometry(repo, M, N)
    rhs, loads = data[4:6]
    assemble_positive.M, assemble_positive.N = M, N
    assemble_positive.SIZE, assemble_positive.CORE = SIZE, 0.
    assemble_positive.prepare(repo, 5)
    left = np.flatnonzero(np.arange(SIZE) % N < N//2)
    raw = assemble_positive.form(left)[0]
    original = actions.Original(raw, M, N)
    folded = raw[:, left]+raw[:, original.perm[left]]
    x = np.linalg.solve(folded, actions.phase.centered(rhs)[left])
    z = np.linalg.solve(folded.T, 2*actions.phase.centered(loads).T[left])
    xx, zz = actions.expanded(original, x, z)
    # Assemble the unpaired matrix from its individual stored words without
    # using the tiled multiplication code.
    full = np.empty((SIZE, SIZE), dtype=complex)
    for index, row in enumerate(left):
        full[row] = raw[index]
        full[row//N*N+N-1-row%N] = raw[index].reshape(-1, N)[:, ::-1].ravel()
    frozen = actions.phase.ball_matrix(full)
    reference = [actions.bounds.read(target/f"row-{i}.json") for i in range(SIZE)]
    if [v["row"] for v in reference] != list(range(SIZE)):
        raise ValueError("Wrong reference identity")
    finite, infinite = [acb_mat([[actions.bounds.complex_ball(v)
                                  for v in record["data"][side]] for record in reference])
                        for side in range(2)]
    delta = maximum_row(finite - frozen)
    if not delta < arb("1e-5"):
        raise ValueError("Original row tolerance exceeded")
    even = acb_mat([[frozen[int(i), int(j)]+frozen[int(i), int(original.perm[j])]
                     for j in left] for i in left])
    k = maximum_row(even.inv())
    receipt, r, d = actions.certify(data, original, x, z, k, delta, out, "M2/N8", chunk=6, inner=7)
    direct = [rhs - frozen*actions.phase.ball_matrix(xx),
              loads.transpose() - frozen.transpose()*actions.phase.ball_matrix(zz)]
    for matrix, rows in zip(direct, (r, d), strict=True):
        for i, j in np.ndindex(SIZE, 4):
            if not rows[j][i].contains(matrix[i, j]):
                raise ValueError("Independent residual escaped the reported interval")
    limits = []
    for operator, prefix in [(finite, "finite_"), (infinite, "")]:
        truth = loads*operator.solve(rhs)
        ratios = []
        for index, record in enumerate(receipt["observations"]):
            obs, drive = divmod(index, 4)
            if (record["wing_quantity"] != actions.observe.LABELS[obs]
                    or record["drive"] != actions.observe.DRIVES[drive]):
                raise ValueError("Lost original drive or observation")
            center = actions.bounds.complex_ball(record[prefix+"center"])
            radius = actions.bounds.upper(record[prefix+"radius"])
            # The reported center is itself a complex interval. Choose one
            # point inside it and require that its radius contains the entire
            # independent reference interval. Do not count the center's own
            # uncertainty against the separate perturbation allowance.
            value = truth[obs, drive]
            def inside(interval, target):
                return target.mid() if interval.contains(target.mid()) else interval.mid()
            witness = acb(inside(center.real, value.real), inside(center.imag, value.imag))
            if not center.contains(witness):
                raise ValueError("Incorrect center witness")
            distance = abs(witness-value).upper()
            if not distance < radius:
                raise ValueError(f"Unresolved observation {prefix}{index}: {distance}, {radius}")
            if not abs(center-truth[obs, (drive+1)%4]).lower() > radius:
                raise ValueError("Drive exchange escaped the control")
            ratios.append(float(distance/radius))
        limits.append(max(ratios))
    first = out/"original-00000.json"
    prior = first.read_bytes()
    raw_record = json.loads(prior)
    raw_record["data"]["values"][0]["row"] = 1
    first.write_text(json.dumps(raw_record))
    try:
        actions.certify(data, original, x, z, k, delta, out, "M2/N8", chunk=6, inner=7)
    except ValueError as exc:
        if "Invalid original action record" not in str(exc):
            raise
    else:
        raise ValueError("Modified original row accepted")
    first.write_bytes(prior)
    resumed, _, _ = actions.certify(data, original, x, z, k, delta, out, "M2/N8", chunk=6, inner=7)
    if resumed != receipt:
        raise ValueError("Resumed observation differs")
    return dict(case=[5, M, N], original_rows=SIZE, primal_and_dual_residuals=SIZE*8,
                independent_closed_age_integrals=SIZE*2*N, finite_observations=16,
                semi_infinite_observations=16, exchanged_drives_rejected=32,
                max_distance_over_radius=limits, delta_upper=str(delta),
                observations_sha256=actions.recover.digest(out/"observations.json"))


if __name__ == "__main__":
    repo = Path(sys.argv[1])
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        generate(repo, root, 4)
        campaign = root / "actions"
        campaign.mkdir()
        print(json.dumps(check(repo, root, campaign), indent=2))
