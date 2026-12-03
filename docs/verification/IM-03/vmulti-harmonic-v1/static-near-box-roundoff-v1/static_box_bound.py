"""Shared forward-error certificate of the actual static segment projection."""
from collections import defaultdict
from dataclasses import dataclass
import json
from hashlib import file_digest
from itertools import product
from pathlib import Path
import sys
from time import monotonic

from flint import arb
import numpy as np

import certify_phase as phase
import horizontal_wake
from batch_bridge import Interval
from eight_bridge import exact_complex, static_kernel
from roundoff_bridge import Q48_SHA

U = arb(2) ** -53
TINY = arb(2) ** -1074
ROW_BUDGET = arb("7.18475e-5")
ROWS = [6078, 6079, 6206, 6207]


def upper(x):
    return x.upper()


def join(values):
    result = values[0]
    for v in values[1:]:
        result = result.union(v)
    return result


def err_for(value, error):
    # One rounded-to-nearest arithmetic operation including gradual underflow.
    return upper(error + U * (upper(abs(value)) + error) + TINY)


@dataclass
class Bound:
    value: arb
    error: arb

    def known_range(self, exact):
        low, high = max(self.value.lower(), exact.lower()), min(self.value.upper(), exact.upper())
        if not low <= high:
            raise ValueError("Different interval for the same proven geometry")
        return Bound(self.value.intersection(exact), self.error)

    def __neg__(self):
        return Bound(-self.value, self.error)

    def add(self, other):
        value = self.value + other.value
        return Bound(value, err_for(value, self.error + other.error))

    def sub(self, other):
        return self.add(-other)

    def mul(self, other):
        value = self.value * other.value
        error = upper(abs(self.value)) * other.error + upper(abs(other.value)) * self.error
        error += self.error * other.error
        return Bound(value, err_for(value, error))

    def div(self, other):
        denom = abs(other.value).lower()
        if not denom > other.error:
            raise ValueError("Rounded denominator may contain zero")
        value = self.value / other.value
        error = (self.error + upper(abs(value)) * other.error) / (denom - other.error)
        return Bound(value, err_for(value, error))

    def sqrt(self, exact_root):
        root_lower = exact_root.lower()
        min_value = self.value.lower() - self.error
        if not min_value > 0 or not root_lower > 0:
            raise ValueError("Rounded sqrt argument is not known positive")
        error = self.error / (root_lower + min_value.sqrt())
        return Bound(exact_root, err_for(exact_root, error))


def sum_products(lhs, rhs, exact_value):
    # Three products and at most three sums. This also bounds reassociation
    # and contractions of the same terms by the same six-operation majorant.
    error_inputs = sum(upper(abs(a.value)) * b.error + upper(abs(b.value)) * a.error + a.error * b.error
                       for a, b in zip(lhs, rhs, strict=True))
    normalized = sum((upper(abs(a.value)) + a.error) * (upper(abs(b.value)) + b.error)
                     for a, b in zip(lhs, rhs, strict=True))
    gamma = 6 * U / (1 - 6 * U)
    return Bound(exact_value, upper(error_inputs + gamma * normalized + 12 * TINY))


def exact_geometry(q, a, b):
    edge = phase.sub(b, a)
    offset = phase.sub(q, a)
    edge2 = phase.dot(edge, edge)
    length = edge2.sqrt()
    unit = tuple(v / length for v in edge)
    head = phase.dot(offset, unit)
    tail = head - length
    transverse = tuple(o - head * u for o, u in zip(offset, unit, strict=True))
    r2 = phase.dot(transverse, transverse)
    h2r = head * head + r2
    t2r = tail * tail + r2
    first, last = h2r.sqrt(), t2r.sqrt()
    sign = head * tail
    if sign > 0:
        branch = "same"
        direction = 1 if head > 0 else -1
        hpt = head + tail
        hlt = head * last + tail * first
        ab = first * last
        denom = ab * hlt
        numerator = length * hpt
    elif sign < 0:
        branch = "opposite"
        direction = 0
        hf, tl = head / first, tail / last
        numerator = hf - tl
        denom = r2
    else:
        raise ValueError("A receiver is on an endpoint normal")
    cross = unit[0] * offset[1] - unit[1] * offset[0]
    return locals()


def summarize_group(pairs):
    stats = [g for g, _ in pairs]

    def geom(name):
        vals = [g[name] for g in stats]
        if isinstance(vals[0], tuple):
            return tuple(join(list(v)) for v in zip(*vals, strict=True))
        return join(vals)

    def original_axis(name):
        return tuple(Bound(v, max(upper(abs(g[name][axis] - arb(float(b[name][axis]))))
                                 for g, b in pairs))
                     for axis, v in enumerate(geom(name)))

    q, a, b = (original_axis(key) for key in ("q", "a", "b"))
    edge = [v.sub(w).known_range(t) for v, w, t in zip(b, a, geom("edge"), strict=True)]
    off = [v.sub(w).known_range(t) for v, w, t in zip(q, a, geom("offset"), strict=True)]
    length = sum_products(edge, edge, geom("edge2")).sqrt(geom("length"))
    unit = [v.div(length).known_range(t) for v, t in zip(edge, geom("unit"), strict=True)]
    head = sum_products(off, unit, geom("head"))
    tail = head.sub(length).known_range(geom("tail"))
    # Prove branch is the same in the ideal and the shipped expression;
    # ensure the product sign cannot underflow to zero.
    sign = head.mul(tail).known_range(geom("sign"))
    if not abs(sign.value).lower() > sign.error:
        raise ValueError("Branch at zero may change under rounding")
    transverse = [p.sub(head.mul(u)).known_range(t)
                  for p, u, t in zip(off, unit, geom("transverse"), strict=True)]
    r2 = sum_products(transverse, transverse, geom("r2"))
    ha = head.mul(head).add(r2).known_range(geom("h2r")).sqrt(geom("first"))
    ta = tail.mul(tail).add(r2).known_range(geom("t2r")).sqrt(geom("last"))
    branch = stats[0]["branch"]
    if branch == "same":
        hpt = head.add(tail).known_range(geom("hpt"))
        numerator = length.mul(hpt).known_range(geom("numerator"))
        hlt = head.mul(ta).add(tail.mul(ha)).known_range(geom("hlt"))
        ab = ha.mul(ta).known_range(geom("ab"))
        denominator = ab.mul(hlt).known_range(geom("denom"))
    else:
        numerator = head.div(ha).known_range(geom("hf")).sub(
            tail.div(ta).known_range(geom("tl"))).known_range(geom("numerator"))
        denominator = r2
    integral = numerator.div(denominator)
    cross = unit[0].mul(off[1]).sub(unit[1].mul(off[0])).known_range(geom("cross"))
    prepi = cross.mul(integral)
    pi = Bound(4 * phase.PI, upper(abs(4 * phase.PI - arb(float(4 * np.pi)))))
    value = prepi.div(pi)
    return dict(coefficient_error=value.error, magnitude=upper(abs(value.value)),
                line_distance_lower=geom("r2").lower().sqrt().lower(),
                endpoint_distance_lower=min(geom("first").lower(), geom("last").lower()),
                segment_length_lower=geom("length").lower(),
                branch_distance_lower=abs(sign.value).lower(),
                branch_distance_error_upper=sign.error,
                denominator_absolute_lower=abs(denominator.value).lower())


def audit_frozen_primitives(p, starts, ends):
    """Check the actual finite inputs to opaque NumPy reductions and roots."""
    e = ends - starts
    rounded_square_sum = np.add.reduce(e * e, axis=1)
    lengths = np.linalg.norm(e, axis=1)
    if not np.array_equal(np.sqrt(rounded_square_sum).view(np.uint64), lengths.view(np.uint64)):
        raise ValueError("Norm replay used a different formula")
    u = e / lengths[:, None]
    away = p[:, None, :] - starts
    h = np.einsum("qec,ec->qe", away, u)
    t = h - lengths
    pt = away - h[:, :, None] * u
    d2 = np.einsum("qec,qec->qe", pt, pt)
    first_arg, last_arg = h**2 + d2, t**2 + d2

    def scalar(y):
        return arb(float(y))

    def dot_check(a, b, computed):
        exact_terms = [scalar(x) * scalar(y) for x, y in zip(a, b, strict=True)]
        error = abs(sum(exact_terms) - scalar(computed))
        eps = (6 * U / (1 - 6 * U)) * sum(abs(k) for k in exact_terms) + 12 * TINY
        if not error <= eps:
            raise ValueError("Frozen reduction exceeds the roundoff model")

    for j in range(len(starts)):
        dot_check(e[j], e[j], rounded_square_sum[j])
        for i in range(len(p)):
            dot_check(away[i,j], u[j], h[i,j])
            dot_check(pt[i,j], pt[i,j], d2[i,j])

    roots = (
        (rounded_square_sum, lengths), (first_arg, np.sqrt(first_arg)), (last_arg, np.sqrt(last_arg))
    )
    for args, result in roots:
        for arg, value in zip(args.flat, result.flat, strict=True):
            root = scalar(arg).sqrt()
            if not abs(root - scalar(value)) <= U * abs(root) + TINY:
                raise ValueError("Frozen sqrt exceeds the roundoff model")
    return dict(dot_checks=len(starts) * (1 + 2 * len(p)),
                sqrt_checks=len(starts) * (1 + 2 * len(p)))


def control_and_document(label, columns, inputs):
    closed, q, actual, obj, saved = inputs
    cols = list(columns)
    groups = defaultdict(list)
    membership = {}
    for row, col, edge in product(ROWS, cols, range(4)):
        a, b = closed[col][edge], closed[col][(edge + 1) % 4]
        geom = exact_geometry(q[row], a, b)
        rounded = dict(q=actual[row], a=obj[col][edge], b=obj[col][(edge + 1) % 4])
        key = edge, geom["branch"], geom["direction"]
        groups[key].append((geom, rounded))
        membership[row,col,edge] = key

    summaries = {key: summarize_group(points) for key, points in groups.items()}
    def four_edges(edge_sets):
        result = Bound(arb(0), arb(0))
        for edge_keys in edge_sets:
            edge_summaries = [summaries[key] for key in edge_keys]
            error = max(v["coefficient_error"] for v in edge_summaries)
            mag = max(v["magnitude"] for v in edge_summaries)
            result = result.add(Bound(arb(0, mag), error))
        return result.error
    all_edges = four_edges(([k for k in groups if k[0] == e] for e in range(4)))
    columns_bounds = {
        c: four_edges(({membership[r,c,e] for r in ROWS} for e in range(4)))
        for c in cols
    }
    l1 = upper(sum(columns_bounds.values()))
    if not l1 <= upper(len(cols) * all_edges):
        raise ValueError("Column grouping increased the uniform upper bound")

    wide_geometry = [q[i] for i in ROWS]
    wide_set = [p for c in cols for p in closed[c]]
    receiver_box = tuple(join(list(x)) for x in zip(*wide_geometry, strict=True))
    release_box = tuple(join(list(x)) for x in zip(*wide_set, strict=True))
    touches = all(a.overlaps(b) for a, b in zip(receiver_box, release_box, strict=True))
    if not touches:
        raise ValueError("Expected an overlapping raw coordinate box")

    all_exact = []
    coordinate_q = tuple(Interval.balls(x)[:, None] for x in zip(*wide_geometry, strict=True))
    coordinate_corners = tuple(tuple(Interval.balls(c)[None,:] for c in zip(*vs, strict=True))
                               for vs in zip(*[closed[j] for j in cols], strict=True))
    optimized_uncorrelated = static_kernel(coordinate_q, coordinate_corners, Interval.balls([4*phase.PI]))
    observed_max = arb(0)
    omitted_witnesses = 0
    for i, row in enumerate(ROWS):
        entries = []
        for k, col in enumerate(cols):
            exact_value = sum(phase.project(q[row], a, b) for a, b in phase.edges(closed[col]))
            delta = abs(exact_value - exact_complex(saved[row, col]))
            if not delta.upper() <= columns_bounds[col]:
                raise ValueError("Group bound missed an independent full coefficient")
            old_interval = (optimized_uncorrelated[i, k] - Interval.exact(saved[row, col].real)).mag().item()
            observed_max = max(observed_max, arb(float(old_interval)))
            entries.append(delta)
            omitted_witnesses += int(delta.lower() > 0)
        all_exact.append(sum(z.upper() for z in entries).upper())
    if not omitted_witnesses or not l1 < ROW_BUDGET:
        raise ValueError("Pilot did not demonstrate the required separation")
    primitive_audit = defaultdict(int)
    for e in range(4):
        result = audit_frozen_primitives(actual[ROWS], obj[cols,e], obj[cols,(e+1)%4])
        for kind, count in result.items():
            primitive_audit[kind] += count
    return dict(name=label, rows=ROWS, columns=cols, edge_pair_count=len(ROWS)*len(cols)*4,
                raw_aabb_intersection=touches,
                common_row_subblock_l1_upper=str(l1),
                uniform_six_column_l1_upper=str(upper(len(cols)*all_edges)),
                common_row_budget_fraction=str(upper(l1/ROW_BUDGET)),
                largest_independent_row_subblock_l1_upper=str(max(all_exact)),
                largest_old_coefficient_interval_upper=str(observed_max),
                omit_all_arithmetic_disproved_coefficients=omitted_witnesses,
                frozen_primitive_audit=primitive_audit,
                group_edge_bounds=[
                    dict(edge_role=key[0], branch=key[1], direction=key[2], pair_count=len(groups[key]),
                         **{k:str(v) for k,v in bounds.items()})
                    for key,bounds in sorted(summaries.items())
                ])


def main(repo, archive):
    start=monotonic()
    _, closed, _, q = phase.geometry(32,128)
    ref, _ = horizontal_wake.load_inputs(repo)
    _, actual, normals, _, panels = ref.received_context(0,32,128)
    if not np.all(normals[ROWS] == (0,0,1)):
        raise ValueError("Expected horizontal normal")
    with archive.open("rb") as raw:
        if file_digest(raw,"sha256").hexdigest()!=Q48_SHA:
            raise ValueError("Original Gauss48 matrix content changed")
    saved = np.load(archive,allow_pickle=False,mmap_mode="r")
    tests = (("same chord box",range(6077,6083)), ("next chord box",range(6205,6211)))
    result = []
    for label, col_range in tests:
        cols = list(col_range)
        replay = ref.ring_projection(actual[ROWS], normals[ROWS], panels[cols], 0)
        if not np.array_equal(replay.view(np.uint64),saved[np.ix_(ROWS,cols)].real.view(np.uint64)):
            raise ValueError("Frozen static small replay did not match stored coefficient")
        result.append(control_and_document(label, cols, (closed,q,actual,panels,saved)))
    print(json.dumps(dict(group_count=len(result),results=result,elapsed_seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
