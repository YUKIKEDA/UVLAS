"""Finite Gauss48 roundoff on the eight original near/far rows."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import acb, arb
import numpy as np

from batch_bridge import Interval, coefficient_sum, shared_finite_inputs
import certify_phase as phase
from group_age_bound import box, interval_gap
import horizontal_wake
import near_far_rows as previous
import roundoff_bridge as older


def magnitude(re, im):
    return (Interval.exact(re.mag()) + Interval.exact(im.mag())).hi


def magnitude_lower(re, im):
    def lower(value):
        return np.where((value.lo <= 0) & (value.hi >= 0), 0.,
                        np.minimum(np.abs(value.lo), np.abs(value.hi)))

    # The complex norm is at least either absolute component.
    return np.maximum(lower(re), lower(im))


def abs1(values):
    if not len(values):
        return 0.
    return float(Interval.exact(values).sum().hi)


def static_kernel(q, corners, four_pi):
    value = Interval.exact(0)
    for j in range(4):
        xa, ya, za = corners[j]
        xb, yb, zb = corners[(j + 1) % 4]
        rx, ry, rz = q[0] - xa, q[1] - ya, q[2] - za
        sx, sy, sz = q[0] - xb, q[1] - yb, q[2] - zb
        left_l = (rx.square() + ry.square() + rz.square()).sqrt()
        right_l = (sx.square() + sy.square() + sz.square()).sqrt()
        lengths = left_l * right_l
        cross = ry * (xb - xa) - rx * (yb - ya)
        denominator = four_pi * lengths * (lengths + rx * sx + ry * sy + rz * sz)
        value = value + cross * (left_l + right_l) / denominator
    return value


def cross_wing_kernels(q, endpoints, shift, four_pi):
    x, y, z = q
    rx, ry, rz = endpoints
    left_x, right_x = x - rx[:, :-1, :], x - rx[:, 1:, :]
    left_y, right_y = y - ry[:, :-1, :], y - ry[:, 1:, :]
    dz = z - rz[:, :-1, :]
    dz_all = z - rz

    def segment(xa, ya, xb, yb, height, cross):
        z2 = height.square()
        la = (xa.square() + ya.square() + z2).sqrt()
        lb = (xb.square() + yb.square() + z2).sqrt()
        lr = la * lb
        return (cross * (la + lb) /
                (four_pi * lr * (lr + xa * xb + ya * yb + z2)))

    release = segment(left_x - shift, left_y, right_x - shift, right_y, dz,
                      left_x * right_y - right_x * left_y + shift * (left_y - right_y))
    dx, dy = x - rx, y - ry
    extent = Interval.exact(128)
    long = segment(dx - shift, dy, dx - extent, dy, dz_all, (extent - shift) * dy)
    return release + (long[:, 1:, :] - long[:, :-1, :])


def bit_matches(a, b):
    return ((a.real.view(np.uint64) == b.real.view(np.uint64)) &
            (a.imag.view(np.uint64) == b.imag.view(np.uint64)))


def verify_direct_rectangle(re, im, old_ball):
    rect = (arb(float(re.lo)), arb(float(re.hi)), arb(float(im.lo)), arb(float(im.hi)))
    inner = (old_ball.real.lower(), old_ball.real.upper(),
             old_ball.imag.lower(), old_ball.imag.upper())
    if not (rect[0] <= inner[0] <= inner[1] <= rect[1] and rect[2] <= inner[2] <= inner[3] <= rect[3]):
        raise ValueError("Array sum does not enclose the independent Arb calculation")


def exact_complex(z):
    return acb(arb(float(z.real)), arb(float(z.imag)))


def evaluate(repo, archive, row_ids, dy_chunk):
    np.seterr(divide="raise", over="raise", invalid="raise", under="ignore")
    if dy_chunk != 16:
        raise ValueError("Use the same 16-span partition as the preceding evidence")
    start = monotonic()
    matrix = older.read_matrix(archive)
    matrix_at = monotonic()
    base = repo / older.BASE
    earlier_file = base / "near-far-original-rows-v1" / "eight.json"
    earlier_manifest = json.loads((earlier_file.parent / "manifest.json").read_bytes())["artifacts"]
    expected = next(p["sha256"] for p in earlier_manifest if p["file"] == "eight.json")
    earlier_raw = earlier_file.read_bytes()
    if sha256(earlier_raw).hexdigest() != expected:
        raise ValueError("Earlier near/far evidence changed")
    old = {r["row"]: r for r in json.loads(earlier_raw)["rows"]}
    _, closed, strips, points = phase.geometry(older.M, older.N)
    corners = tuple(tuple(Interval.balls(c)[None, :] for c in zip(*vertices, strict=True))
                    for vertices in zip(*closed, strict=True))
    panel_boxes = [box(panel) for panel in closed]
    four_pi = Interval.balls([4 * phase.PI])
    math_rule, _, term, _, shared = shared_finite_inputs(repo)
    verify_nodes = older.finite_rule(repo)
    ref, _ = horizontal_wake.load_inputs(repo)
    wings, q, normals, _, panels = ref.received_context(0, older.M, older.N)
    ages = ref.subdivide(ref.age_partition(q, wings), 4)
    geometry_at = monotonic()
    q_actual = q[row_ids]
    norm_actual = normals[row_ids]
    b_static = ref.ring_projection(q_actual, norm_actual, panels, 0)
    b_dynamic = horizontal_wake.reduce_wake(ref)(q_actual, norm_actual, wings, 0, ages, 48)
    expand = np.array([c for c, _, _ in strips])
    replayed = b_static.astype(np.complex128)
    replayed[:, expand] += b_dynamic
    saved = matrix[row_ids]
    matches = bit_matches(replayed, saved)
    prep_at = monotonic()

    coords = [points[i] for i in row_ids]
    q_boxes = [box([p]) for p in coords]
    a_q = tuple(Interval.balls(c)[:, None] for c in zip(*coords, strict=True))
    static = static_kernel(a_q, corners, four_pi)
    b_static_as_interval = Interval.exact(b_static)
    static_diff = static - b_static_as_interval
    static_at = monotonic()

    collected = []
    exact_terminal = [Interval.balls([term.real]), Interval.balls([term.imag])]
    aq = tuple(a[:, :, None] for a in a_q)
    q_count = 0
    direct_by_part = {"near": 0, "far": 0}
    for wing in range(2):
        for left in range(0, older.N, dy_chunk):
            group = strips[wing * older.N + left:wing * older.N + min(left + dy_chunk, older.N)]
            coords_te = [l for _, l, _ in group] + [group[-1][2]]
            te = tuple(Interval.balls(c)[None, :, None] for c in zip(*coords_te, strict=True))
            try:
                rings = cross_wing_kernels(aq, te, math_rule[0], four_pi)
            except ValueError as e:
                raise ValueError(f"Dynamic group {wing}/{left} for rows {row_ids}: {e}") from e
            q_count += len(row_ids) * math_rule[0].lo.size * (2 * len(group) + 1)
            moving = coefficient_sum(rings, math_rule)
            terminal_arb = [
                phase.project(p, phase.shift_x(b, phase.LENGTH), phase.shift_x(a, phase.LENGTH)).real
                for p in coords for _, a, b in group
            ]
            terminal_flat = Interval.balls(terminal_arb)
            shape = (len(row_ids), len(group))
            terminal = Interval(terminal_flat.lo.reshape(shape), terminal_flat.hi.reshape(shape))
            collected.append(tuple(a + terminal * b for a, b in zip(moving, exact_terminal, strict=True)))
    dynamic = tuple(Interval(np.concatenate([g[k].lo for g in collected], axis=1),
                             np.concatenate([g[k].hi for g in collected], axis=1))
                    for k in range(2))
    dynamic_at = monotonic()

    b_dyn = Interval.exact(b_dynamic.real), Interval.exact(b_dynamic.imag)
    dyn_diff = tuple(a - b for a, b in zip(dynamic, b_dyn, strict=True))
    dyn_bound = magnitude(*dyn_diff)
    # For nonrelease columns the frozen component equals the archived real term.
    # Check final addition for all coefficients, even when exact equality is false.
    all_im = np.zeros_like(b_static)
    all_im[:, expand] = b_dynamic.imag
    all_re = np.zeros_like(b_static)
    all_re[:, expand] = b_dynamic.real
    add_diff_r = b_static_as_interval + Interval.exact(all_re) - Interval.exact(saved.real)
    add_diff_re = add_diff_r.mag()
    same_nonadd = np.ones(saved.shape, dtype=bool)
    same_nonadd[:, expand] = False
    add_diff_re[same_nonadd & matches] = 0
    add_diff = (Interval.exact(add_diff_re) +
               Interval.exact((Interval.exact(all_im) - Interval.exact(saved.imag)).mag())).hi

    true_re = static[:, expand] + dynamic[0]
    true_im = dynamic[1]
    full_diff_r = static - Interval.exact(saved.real)
    full_lo, full_hi = full_diff_r.lo.copy(), full_diff_r.hi.copy()
    re_dynamic = true_re - Interval.exact(saved.real[:, expand])
    full_lo[:, expand], full_hi[:, expand] = re_dynamic.lo, re_dynamic.hi
    full_i_lo, full_i_hi = np.zeros_like(full_lo), np.zeros_like(full_hi)
    im_dynamic = true_im - Interval.exact(saved.imag[:, expand])
    full_i_lo[:, expand], full_i_hi[:, expand] = im_dynamic.lo, im_dynamic.hi
    full_difference = magnitude(Interval(full_lo, full_hi), Interval(full_i_lo, full_i_hi))
    full_lower = magnitude_lower(Interval(full_lo, full_hi), Interval(full_i_lo, full_i_hi))
    for component in (static_diff.mag(), dyn_bound, add_diff, full_difference, full_lower):
        if not np.isfinite(component).all() or (component < 0).any():
            raise ValueError("Invalid error bound")

    records = []
    omission = dict(static_near=0, static_far=0, dynamic_near=0, dynamic_far=0, addition=0)
    for i, original in enumerate(row_ids):
        prior = old[original]
        if sha256(saved[i].astype("<c16", copy=False).tobytes()).hexdigest() != prior["row_sha256"]:
            raise ValueError("Mismatched saved row owner")
        is_dynamic = ~same_nonadd[i]
        far_static = np.array([any(interval_gap(q_boxes[i], p, d) > arb(1) / 4 for d in range(3))
                               for p in panel_boxes])
        near_dynamic = np.zeros(2 * older.N, dtype=bool)
        for group in prior["partition"]:
            lo = group["source_wing"] * older.N + group["first_span"]
            near_dynamic[lo:lo + 16] = group["gauss_order"] is None
        actual_counts = {
            "static_near": int(np.count_nonzero(~far_static & ~is_dynamic)),
            "static_far": int(np.count_nonzero(far_static & ~is_dynamic)),
            "age_near_direct": int(np.count_nonzero(near_dynamic)),
            "age_far_certified": int(np.count_nonzero(~near_dynamic)),
        }
        if actual_counts != prior["counts"]:
            raise ValueError("Changed near/far roles")
        # Independent 96-bit roundoff cross-check for one moving near and
        # one moving far column per eligible row.
        p = coords[i]
        control = dict(static_near=0, static_far=0, dynamic_near=0, dynamic_far=0, addition=0)
        for name, mask in zip(("near", "far"), (near_dynamic, ~near_dynamic), strict=True):
            choices = np.flatnonzero(mask)
            if not len(choices):
                continue
            midpoint = np.abs(dyn_diff[0].lo[i, choices] / 2 + dyn_diff[0].hi[i, choices] / 2)
            midpoint += np.abs(dyn_diff[1].lo[i, choices] / 2 + dyn_diff[1].hi[i, choices] / 2)
            j = choices[np.argmax(midpoint)]
            _, l, r = strips[j]
            end = phase.project(p, phase.shift_x(r, phase.LENGTH), phase.shift_x(l, phase.LENGTH))
            independent = (previous.release_integral(p, l, r, verify_nodes) +
                           previous.longitudinal_integral(p, r, verify_nodes) -
                           previous.longitudinal_integral(p, l, verify_nodes) + term * end)
            verify_direct_rectangle(dynamic[0][i, j], dynamic[1][i, j], independent)
            direct_by_part[name] += 1
            column = expand[j]
            s = sum(phase.project(p, a, b) for a, b in phase.edges(closed[column]))
            stored_s = exact_complex(b_static[i, column])
            stored_w = exact_complex(b_dynamic[i, j])
            stored_a = exact_complex(saved[i, column])
            only_static = abs(s - stored_s).upper()
            only_add = abs(stored_s + stored_w - stored_a).upper()
            error = abs(s + independent - stored_a).lower()
            if error > only_static + only_add:
                control[f"dynamic_{name}"] += 1
            if abs(stored_s + stored_w - stored_a).lower() > 0:
                control["addition"] += 1
        for name, flag in zip(("near", "far"), (~far_static & ~is_dynamic, far_static & ~is_dynamic), strict=True):
            choices = np.flatnonzero(flag)
            midpoint = np.abs(static_diff.lo[i, choices] / 2 + static_diff.hi[i, choices] / 2)
            j = choices[np.argmax(midpoint)]
            known = sum(phase.project(p, a, b) for a, b in phase.edges(closed[j]))
            verify_direct_rectangle(static[i, j], Interval.exact(0), known)
            if abs(known - exact_complex(saved[i, j])).lower() > 0:
                control[f"static_{name}"] += 1
        skip_dynamic = ((Interval.exact(static_diff.mag()[i, expand]) +
                         Interval.exact(add_diff[i, expand])).hi < full_lower[i, expand])
        skip_static = (full_lower[i] > add_diff[i]) & ~is_dynamic
        for key, count in control.items():
            omission[key] += count
        records.append({
            "row": original,
            "origin_counts": actual_counts,
            "reproduced_binary64_coefficients": int(np.count_nonzero(matches[i])),
            "frozen_static_nonrelease_bits_reproduced": int(np.count_nonzero(matches[i, ~is_dynamic])),
            "frozen_dynamic_assembled_bits_reproduced": int(np.count_nonzero(matches[i, is_dynamic])),
            "direct_finite_to_saved_l1_upper": abs1(full_difference[i]),
            "static_near_nonrelease_l1_upper": abs1(static_diff.mag()[i, ~far_static & ~is_dynamic]),
            "static_far_nonrelease_l1_upper": abs1(static_diff.mag()[i, far_static & ~is_dynamic]),
            "static_under_near_release_l1_upper": abs1(static_diff.mag()[i, expand[near_dynamic]]),
            "static_under_far_release_l1_upper": abs1(static_diff.mag()[i, expand[~near_dynamic]]),
            "moving_near_l1_upper": abs1(dyn_bound[i, near_dynamic]),
            "moving_far_l1_upper": abs1(dyn_bound[i, ~near_dynamic]),
            "last_addition_l1_upper": abs1(add_diff[i]),
            "skip_frozen_static_rounding_disproved_nonrelease": int(np.count_nonzero(skip_static)),
            "skip_frozen_dynamic_rounding_disproved_near": int(np.count_nonzero(skip_dynamic & near_dynamic)),
            "skip_frozen_dynamic_rounding_disproved_far": int(np.count_nonzero(skip_dynamic & ~near_dynamic)),
            "independent_arb_omission_witnesses": control,
        })
    if not matches.all():
        raise ValueError("Frozen reduction did not recover original bytes")
    if len(row_ids) == len(previous.ROWS) and not all(omission.values()):
        raise ValueError(f"An omitted-term negative control was not reached: {omission}")
    end = monotonic()
    dynamic_columns_near = sum(r["origin_counts"]["age_near_direct"] for r in records)
    if dynamic_columns_near % dy_chunk:
        raise ValueError("A near release classification spans only part of a group")
    near_work = dynamic_columns_near // dy_chunk * (2 * dy_chunk + 1) * math_rule[0].lo.size
    print(json.dumps({
        "rows": records,
        "original_columns_per_row": saved.shape[1],
        "static_edge_occurrences_evaluated": len(row_ids) * saved.shape[1] * 4,
        "moving_edge_node_evaluations": q_count,
        "moving_near_edge_node_evaluations": near_work,
        "moving_far_edge_node_evaluations": q_count - near_work,
        "dynamic_chunk_columns": dy_chunk,
        "direct_checks_by_part": direct_by_part,
        "independent_arb_omission_witness_count": omission,
        "seconds": dict(matrix=matrix_at-start, geometry=geometry_at-matrix_at,
                        frozen_replay=prep_at-geometry_at,
                        static=static_at-prep_at, dynamic=dynamic_at-static_at,
                        controls_and_closing=end-dynamic_at, total=end-start),
    }, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--rows", nargs="+", type=int, default=previous.ROWS)
    p.add_argument("--chunk", type=int, default=16)
    args = p.parse_args()
    evaluate(args.repo, args.archive, list(args.rows), args.chunk)
