#pragma once

#include "pg_rank_storage.hpp"
#include "pg_reference_arithmetic.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <uvlas/structure/pg_global_constraints.hpp>

namespace uvlas::structure::detail {

// For a quadratic in either coordinate, shifting the local origin by two cell half-widths
// gives coefficients a0+2*a1+4*a2 and a1+4*a2. Actual traces can have higher
// degree, cross a boundary, or use a different ordering. Never assume this
// relation: prove it for every global column of the original sparse rows.
using PgSurfaceRow = std::span<const PgTraceSparseEntry>;
inline bool translated_quadratic_row(ReferenceArithmetic& math, PgSurfaceRow current,
                                     PgSurfaceRow previous, PgSurfaceRow linear,
                                     PgSurfaceRow quadratic) {
    constexpr auto limb = IntegerBackend::limb_bits;
    const auto limbs = math.limits.algebra.maximum_work_bits / limb;
    if (limbs < 3 || (quadratic.empty() && linear.empty()))
        return false;
    const auto cap = (limbs - 2) * limb;
    std::array rows{current, previous, linear, quadratic};
    constexpr std::array weights{-1, 1, 2, 4};
    while (true) {
        core::Index column = std::numeric_limits<core::Index>::max();
        for (const auto row : rows)
            if (!row.empty())
                column = std::min(column, row.front().column);
        if (column == std::numeric_limits<core::Index>::max())
            return true;
        // A common denominator product needs at most the sum of the input
        // widths. Sum of absolute multipliers is eight; reserve four bits.
        std::uint64_t width = 4;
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
        const auto shift = [&](core::Index start, core::Index step, core::Index degree) {
            const auto earlier = [&](core::Index i) { return partition_take(original.row(i)); };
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
        return second <= 1 && info.source_row % distance >= slots && shift(row - slots, 1, second);
    }
};
} // namespace uvlas::structure::detail
