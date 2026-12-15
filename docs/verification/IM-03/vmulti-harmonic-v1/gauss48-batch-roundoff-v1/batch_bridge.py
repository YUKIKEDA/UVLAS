"""Enclose one finite Gauss48 block using vectorized directed binary64."""
from dataclasses import dataclass
from hashlib import file_digest
import json
from pathlib import Path
import sys
from time import monotonic

from flint import arb
import numpy as np

import certify_phase as phase
import horizontal_wake
import roundoff_bridge as older


def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


@dataclass
class Interval:
    lo: np.ndarray
    hi: np.ndarray

    @staticmethod
    def exact(value):
        value = np.asarray(value, dtype=np.float64)
        return Interval(value, value)

    @staticmethod
    def balls(values):
        values = tuple(values)
        lo = np.array([float(x.lower()) for x in values])
        hi = np.array([float(x.upper()) for x in values])
        lo, hi = down(lo), up(hi)
        for a, value, b in zip(lo, values, hi, strict=True):
            if not arb(float(a)) <= value or not value <= arb(float(b)):
                raise ValueError("Arb-to-Binary64 interval conversion failed")
        return Interval(lo, hi)

    def __getitem__(self, key):
        return Interval(self.lo[key], self.hi[key])

    def __add__(self, other):
        return Interval(down(self.lo + other.lo), up(self.hi + other.hi))

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        endpoints = (
            self.lo * other.lo, self.lo * other.hi,
            self.hi * other.lo, self.hi * other.hi,
        )
        return Interval(down(np.minimum.reduce(endpoints)), up(np.maximum.reduce(endpoints)))

    def __truediv__(self, other):
        if np.any((other.lo <= 0) & (other.hi >= 0)):
            raise ValueError("Kernel denominator overlaps zero")
        return self * Interval(down(1 / other.hi), up(1 / other.lo))

    def square(self):
        absolute_lo = np.where((self.lo <= 0) & (self.hi >= 0), 0,
                               np.minimum(np.abs(self.lo), np.abs(self.hi)))
        absolute_hi = np.maximum(np.abs(self.lo), np.abs(self.hi))
        return Interval(np.maximum(0, down(absolute_lo * absolute_lo)),
                        up(absolute_hi * absolute_hi))

    def sqrt(self):
        # These operands are sums of squares. Verify the directed roots by
        # squaring endpoints so the platform sqrt is only a starting estimate.
        nonnegative = np.maximum(self.lo, 0)
        lo = np.sqrt(nonnegative)
        hi = np.sqrt(self.hi)
        positive = nonnegative > 0
        for _ in range(4):
            lo = np.maximum(0, down(lo))
            hi = up(hi)
        if np.any(positive & (up(lo * lo) > nonnegative)):
            raise ValueError("Lower sqrt verification failed")
        if np.any(down(hi * hi) < self.hi):
            raise ValueError("Upper sqrt verification failed")
        return Interval(lo, hi)

    def mag(self):
        return np.maximum(np.abs(self.lo), np.abs(self.hi))

    def sum(self):
        u = self
        while u.lo.shape[-1] > 1:
            paired = (u.lo.shape[-1] // 2) * 2
            v = u[..., :paired:2] + u[..., 1:paired:2]
            if paired < u.lo.shape[-1]:
                v = Interval(np.concatenate((v.lo, u.lo[..., -1:]), axis=-1),
                             np.concatenate((v.hi, u.hi[..., -1:]), axis=-1))
            u = v
        return u[..., 0]


def direct(left_x, left_y, right_x, right_y, cross, four_pi):
    left_l = (left_x.square() + left_y.square()).sqrt()
    right_l = (right_x.square() + right_y.square()).sqrt()
    length_product = left_l * right_l
    return cross * (left_l + right_l) / (
        four_pi * length_product *
        (length_product + left_x * right_x + left_y * right_y))


def shared_finite_inputs(repo):
    ref, _ = horizontal_wake.load_inputs(repo)
    wings, q, _, _, _ = ref.received_context(0, older.M, older.N)
    stored_ends = ref.subdivide(ref.age_partition(q, wings), 4)
    exact_ends = [arb(float(x)) for x in stored_ends]
    exact_ends[-1] = phase.TERMINAL
    rule = [arb.legendre_p_root(48, k, weight=True) for k in reversed(range(48))]
    stored_nodes, stored_w = np.polynomial.legendre.leggauss(48)
    root_error = max(abs(x - arb(float(y))).upper()
                     for (x, _), y in zip(rule, stored_nodes, strict=True))
    weight_error = max(abs(w - arb(float(y))).upper()
                       for (_, w), y in zip(rule, stored_w, strict=True))
    if not all(rule[k][0] < rule[k + 1][0] for k in range(47)):
        raise ValueError("Wrong mathematical root order")

    half = np.diff(stored_ends) / 2
    stored_age = (stored_ends[:-1, None] + half[:, None] * (stored_nodes + 1)).ravel()
    stored_weight = ((half[:, None] * stored_w).ravel() * (-1j * ref.OMEGA)
                     * np.exp(-1j * ref.OMEGA * stored_age))
    stored_shift = stored_age * ref.FLOW[0]
    terminal_weight = (-phase.J * phase.OMEGA * phase.TERMINAL).exp() - 1
    true = []
    for a, b in zip(exact_ends[:-1], exact_ends[1:], strict=True):
        half_width = (b - a) / 2
        for node, weight in rule:
            age = a + half_width * (node + 1)
            factor = (half_width * weight * (-phase.J * phase.OMEGA)
                      * (-phase.J * phase.OMEGA * age).exp())
            true.append((phase.U * age, factor.real, factor.imag))

    exact = tuple(Interval.balls(c)[None, None, :] for c in zip(*true, strict=True))
    float_route = tuple(Interval.exact(c)[None, None, :] for c in
                        (stored_shift, stored_weight.real, stored_weight.imag))
    shared = {
        "gauss48_node_max_abs_error_upper": str(root_error),
        "gauss48_weight_max_abs_error_upper": str(weight_error),
        "composed_shift_max_abs_error_upper": float((exact[0] - float_route[0]).mag().max()),
        "composed_complex_weight_l1_error_upper": float(
            (Interval.exact((exact[1] - float_route[1]).mag()) +
             Interval.exact((exact[2] - float_route[2]).mag())).sum().hi.item()),
    }
    return exact, float_route, terminal_weight, np.sum(stored_weight), shared


def kernels(q, nodes, shift, four_pi):
    x, y = q
    rx, ry = nodes
    left_x, right_x = x - rx[:, :-1, :], x - rx[:, 1:, :]
    left_y, right_y = y - ry[:, :-1, :], y - ry[:, 1:, :]
    release = direct(left_x - shift, left_y, right_x - shift, right_y,
                     left_x * right_y - right_x * left_y +
                     shift * (left_y - right_y), four_pi)
    dx = x - rx
    dy = y - ry
    extent = Interval.exact(128)
    long = direct(dx - shift, dy, dx - extent, dy,
                  (extent - shift) * dy, four_pi)
    return release + (long[:, 1:, :] - long[:, :-1, :])


def coefficient_sum(k, weight):
    return (k * weight[1]).sum(), (k * weight[2]).sum()


def group_row_upper(coefficient_bounds):
    return float(Interval.exact(np.max(coefficient_bounds, axis=0)).sum().hi)


def replay_frozen_block(repo, rows, cols):
    ref, _ = horizontal_wake.load_inputs(repo)
    wings, q, normals, _, panels = ref.received_context(0, older.M, older.N)
    ages = ref.subdivide(ref.age_partition(q, wings), 4)
    # All shared stages still use the original age partition and chunk size.
    # The first wing retains one strip so its separate wake indexing is exercised.
    reduced = horizontal_wake.reduce_wake(ref)
    frozen_wake = reduced(q[rows], normals[rows], [wings[0][:, :2], wings[1][:, 40:49]], 0, ages, 48)
    static = ref.ring_projection(q[rows], normals[rows], panels[cols], 0)
    result = static.astype(np.complex128)
    result += frozen_wake[:, 1:]
    return result


def main(repo, archive):
    start = monotonic()
    rows = [older.M * older.N + i * older.N + j
            for i in range(28, 30) for j in range(32, 40)]
    _, closed, source, q = phase.geometry(older.M, older.N)
    strips = source[older.N + 40:older.N + 48]
    cols = [c for c, _, _ in strips]
    points = [q[i] for i in rows]
    endpoints = [v for _, v, _ in strips] + [strips[-1][2]]
    xy = tuple(Interval.balls(x)[:, None, None] for x in zip(*points, strict=True))[:2]
    te = tuple(Interval.balls(x)[None, :, None] for x in zip(*endpoints, strict=True))[:2]
    four_pi = Interval.balls([4 * phase.PI])
    mathem, frozen, terminal_mathem, terminal_binary, shared = shared_finite_inputs(repo)
    # The same exact-geometry kernel is used for the first two traces.
    true_kernel = kernels(xy, te, mathem[0], four_pi)
    frozen_shift_kernel = kernels(xy, te, frozen[0], four_pi)
    true_moving = coefficient_sum(true_kernel, mathem)
    hybrid_moving = coefficient_sum(frozen_shift_kernel, frozen)

    def complex_bound(a, b):
        return (Interval.exact(a.mag()) + Interval.exact(b.mag())).hi

    weight_component = complex_bound(*coefficient_sum(
        true_kernel, (None, mathem[1] - frozen[1], mathem[2] - frozen[2])))
    shift_component = complex_bound(*coefficient_sum(
        true_kernel - frozen_shift_kernel, frozen))
    terminal = [phase.project(p, phase.shift_x(b, phase.LENGTH), phase.shift_x(a, phase.LENGTH)).real
                for p in points for _, a, b in strips]
    static = [sum(phase.project(p, a, b) for a, b in phase.edges(closed[c])).real
              for p in points for c in cols]

    def grid(values):
        i = Interval.balls(values)
        return Interval(i.lo.reshape((len(rows), len(cols))), i.hi.reshape((len(rows), len(cols))))

    static, terminal = grid(static), grid(terminal)
    exact_terminal = Interval.balls([terminal_mathem.real]), Interval.balls([terminal_mathem.imag])
    frozen_terminal = (
        Interval.exact(terminal_binary.real), Interval.exact(terminal_binary.imag))
    terminal_component = complex_bound(*(
        terminal * (a - b) for a, b in zip(exact_terminal, frozen_terminal, strict=True)))
    full_true = (static + true_moving[0] + terminal * exact_terminal[0],
                 true_moving[1] + terminal * exact_terminal[1])
    full_hybrid = (static + hybrid_moving[0] + terminal * frozen_terminal[0],
                   hybrid_moving[1] + terminal * frozen_terminal[1])
    proof_end = monotonic()
    with archive.open("rb") as raw:
        if file_digest(raw, "sha256").hexdigest() != older.Q48_SHA:
            raise ValueError("Reference matrix content changed")
    source_matrix = np.load(archive, allow_pickle=False, mmap_mode="r")
    archived = source_matrix[np.ix_(rows, cols)]
    replayed = replay_frozen_block(repo, rows, cols)
    replay_difference = np.abs(replayed - archived)
    saved = Interval.exact(archived.real), Interval.exact(archived.imag)
    total = complex_bound(*(a - b for a, b in zip(full_true, saved, strict=True)))
    residual = complex_bound(*(a - b for a, b in zip(full_hybrid, saved, strict=True)))
    cover = (Interval.exact(weight_component) + Interval.exact(shift_component) +
             Interval.exact(terminal_component) + Interval.exact(residual)).hi
    if not np.isfinite(total).all() or not np.isfinite(cover).all():
        raise ValueError("Unresolved finite rounding bridge")

    previous = json.loads((repo / older.BASE / "gauss48-roundoff-bridge-v1" / "block.json").read_bytes())
    checks = {e["row"]: {v["column"]: v for v in e["coefficients"]} for e in previous["rows"]}
    known_part = (Interval.exact(weight_component) + Interval.exact(shift_component) +
                  Interval.exact(terminal_component)).hi
    omission_witnesses = 0
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            entry = checks[row][col]
            if min(total[i, j], cover[i, j]) < float(arb(entry["exact_rule_finite_difference_upper"]).upper()):
                raise ValueError("Earlier Arb bridge exceeds new bound")
            if arb(float(known_part[i, j])) < arb(entry["exact_rule_finite_difference_lower"]).lower():
                omission_witnesses += 1
    if omission_witnesses == 0:
        raise ValueError("Dropping residual roundoff must fail at a known entry")
    print(json.dumps({
        "coefficient_count": len(rows) * len(cols),
        "rows": rows, "columns": cols,
        "shared_inputs": shared,
        "common_row_l1_upper_weight": group_row_upper(weight_component),
        "common_row_l1_upper_shift": group_row_upper(shift_component),
        "common_row_l1_upper_terminal": group_row_upper(terminal_component),
        "common_row_l1_upper_other_saved_rounding": group_row_upper(residual),
        "common_row_l1_upper_split": group_row_upper(cover),
        "common_row_l1_upper_direct": group_row_upper(total),
        "nonmoving_arb_edges": len(rows) * len(cols) * 5,
        "moving_arb_integrals": 0,
        "earlier_arb_coefficients_compared": len(rows) * len(cols),
        "dropping_residual_arithmetic_disproved_at_coefficients": omission_witnesses,
        "frozen_small_replay_bitwise_identical_coefficients": int(np.count_nonzero(
            (replayed.real.view(np.uint64) == archived.real.view(np.uint64)) &
            (replayed.imag.view(np.uint64) == archived.imag.view(np.uint64)))),
        "frozen_small_replay_max_abs_difference": float(replay_difference.max()),
        "elapsed_without_archive_hash_seconds": proof_end - start,
        "elapsed_seconds": monotonic() - start,
    }, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
