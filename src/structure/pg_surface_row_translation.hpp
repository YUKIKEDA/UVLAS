#pragma once

#include "pg_rank_storage.hpp"
#include "pg_reference_arithmetic.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <limits>
#include <uvlas/structure/pg_global_constraints.hpp>

namespace uvlas::structure::detail {

// For a quadratic in either coordinate, shifting the local origin by two cell half-widths
// gives coefficients a0+2*a1+4*a2 and a1+4*a2. Actual traces can have higher
// degree, cross a boundary, or use a different ordering. Never assume this
// relation: prove it for every global column of the original sparse rows.
using PgSurfaceRow = std::span<const PgTraceSparseEntry>;

// The largest weight is 16 and there are at most 20 slots. Use
// bit_width of the actual sum so that the single shift keeps its limit.
template <std::size_t N>
inline bool surface_identity(ReferenceArithmetic& math, std::array<PgSurfaceRow, N> rows,
                             const std::array<int, N>& weights) {
    constexpr auto limb = IntegerBackend::limb_bits;
    const auto limbs = math.limits.algebra.maximum_work_bits / limb;
    if (limbs < 3)
        return false;
    const auto cap = (limbs - 2) * limb;
    static_assert(N <= 20);
    unsigned total = 0;
    for (const auto weight : weights) {
        if (weight < -16 || weight > 16)
            return false;
        total += static_cast<unsigned>(weight < 0 ? -weight : weight);
    }
    const auto extra = static_cast<std::uint64_t>(std::bit_width(total));
    while (true) {
        core::Index column = std::numeric_limits<core::Index>::max();
        for (const auto row : rows)
            if (!row.empty())
                column = std::min(column, row.front().column);
        if (column == std::numeric_limits<core::Index>::max())
            return true;
        // A common denominator product needs at most the sum of the input
        // widths plus the bit width of the sum of absolute weights.
        std::uint64_t width = extra;
        Integer sum = 0, denominator = 1;
        for (std::size_t j = 0; j < rows.size(); ++j) {
            auto& row = rows[j];
            if (row.empty() || row.front().column != column)
                continue;
            math.visit(1);
            const auto& x = row.front().coefficient;
            const auto bits = partition_bits(x);
            if (bits > math.limits.algebra.maximum_value_bits || bits > cap - width)
                return false;
            width += bits;
            math.charge(5);
            const auto& raw = ExactFactory::value(x).backend();
            const auto divisor = rank_copy_integer<Integer>(raw.denom());
            sum *= divisor;
            sum += rank_copy_integer<Integer>(raw.num()) * weights[j] * denominator;
            denominator *= divisor;
            row = row.subspan(1);
        }
        if (sum != 0)
            return false;
    }
}

inline bool translated_quadratic_row(ReferenceArithmetic& math, PgSurfaceRow current,
                                     PgSurfaceRow previous, PgSurfaceRow linear,
                                     PgSurfaceRow quadratic) {
    if (quadratic.empty() && linear.empty())
        return false;
    return surface_identity(math, std::array{current, previous, linear, quadratic},
                            std::array{-1, 1, 2, 4});
}

struct PgSurfaceTranslation {
    core::Index distance{}, stride{};

    static PgSurfaceTranslation prepare(ReferenceArithmetic& math,
                                        const PgGlobalConstraints& original,
                                        const PgConstraintSource& block) {
        if (block.kind != PgTraceKind::Connection || block.overlaps < 2)
            return {};
        const auto& face = original.overlaps()[static_cast<std::size_t>(block.first_overlap)];
        if (face.left_edge != -1)
            return {};
        const auto last = static_cast<std::size_t>(block.first_row + block.rows - 1);
        const core::Index stride = 1 + original.original_rows()[last].power % 32;
        const auto slots = stride * stride;
        if (stride < 3 || block.rows % block.overlaps != 0 || block.rows / block.overlaps != slots)
            return {};
        // A branch visits u first, stacked surfaces visit v first.
        core::Index step = 1;
        if (face.right_edge == -1) {
            while (step < block.overlaps / step) {
                math.visit(1);
                ++step;
            }
            if (block.overlaps / step != step || block.overlaps % step != 0)
                return {};
        }
        return {step * slots, stride};
    }

    bool dependent(ReferenceArithmetic& math, const PgGlobalConstraints& original, core::Index row,
                   PgSurfaceRow current) const {
        if (!distance || current.empty())
            return false;
        const auto& info = original.original_rows()[static_cast<std::size_t>(row)];
        const auto power = info.power / 32;
        const auto earlier = [&](core::Index i) { return partition_take(original.row(i)); };
        const auto shift = [&](core::Index start, core::Index step, core::Index degree) {
            return translated_quadratic_row(math, current, earlier(start),
                                            degree == 0 ? earlier(start + step) : PgSurfaceRow{},
                                            earlier(start + (2 - degree) * step));
        };
        if (info.source_row >= distance && power <= 1 && shift(row - distance, stride, power))
            return true;
        // On a stacked surface v is the fast coordinate. Use only a
        // predecessor inside the same strip. For a branch, distance is
        // one cell and there is no such predecessor.
        const auto slots = stride * stride;
        const auto second = info.power % 32;
        const bool has_v = info.source_row % distance >= slots;
        if (second <= 1 && has_v && shift(row - slots, 1, second))
            return true;
        if (power >= stride || second >= stride ||
            info.source_row % slots != power * stride + second)
            return false;
        const bool has_u = info.source_row >= distance;
        if (has_u && has_v && power <= 2 && second <= 2) {
            // Apply the two truncated shifts and subtract their composition. The mixed
            // difference can vanish even if each individual one does not.
            std::array<PgSurfaceRow, 16> rows{};
            std::array<int, 16> weights{};
            rows[0] = current;
            weights[0] = 1;
            std::size_t count = 1;
            const auto add = [&](core::Index i, int weight) {
                rows[count] = earlier(i);
                weights[count++] = weight;
            };
            constexpr auto transform = [](unsigned target, unsigned source) {
                if (target == source)
                    return 1;
                return source == 1 ? 2 : 4;
            };
            for (auto a = power; a <= 2; ++a) {
                const auto i = row - distance + (a - power) * stride;
                const auto x = transform(power, a);
                add(i, -x);
                for (auto b = second; b <= 2; ++b)
                    add(i - slots + b - second, x * transform(second, b));
            }
            for (auto b = second; b <= 2; ++b)
                add(row - slots + b - second, -transform(second, b));
            if (surface_identity(math, rows, weights))
                return true;
        }
        if (stride > 10)
            return false;
        const auto edge = [&](core::Index delta, core::Index step, core::Index degree) {
            if (degree != 2 && degree + 1 != stride)
                return false;
            // The previous cell at +1 and this cell at -1. Do not read
            // higher powers in this cell: only earlier rows are eligible.
            std::array<PgSurfaceRow, 20> rows{};
            std::array<int, 20> weights{};
            std::size_t count = 0;
            const auto base = row - degree * step;
            for (core::Index j = 0; j < stride; ++j) {
                rows[count] = earlier(base - delta + j * step);
                weights[count++] = 1;
            }
            for (core::Index j = 0; j <= degree; ++j) {
                rows[count] = j == degree ? current : earlier(base + j * step);
                weights[count++] = j % 2 == 0 ? -1 : 1;
            }
            return surface_identity(math, rows, weights);
        };
        return (has_u && edge(distance, stride, power)) || (has_v && edge(slots, 1, second));
    }
};
} // namespace uvlas::structure::detail
