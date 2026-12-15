#pragma once
#include "exact_polynomial_detail.hpp"

#include <span>
#include <uvlas/structure/pg_prepared_patch.hpp>

namespace uvlas::structure::detail {
struct ReferenceArithmetic;

// Non-owning view of completed columns in this reduction. Only the lower
// triangle has exact entries. The next column has index offsets.size() - 1.
struct PgFlatLowerView {
    std::span<const core::Index> offsets;
    std::span<const core::Index> indices;
    std::span<const ExactRational> values;
    std::span<const core::Index> lower_ends;

    [[nodiscard]] const ExactRational* match(std::size_t row, const Integer& sum,
                                             const Integer& denominator, std::uint64_t cap,
                                             ReferenceArithmetic& math) const;
};

// Private to one reduction of one immutable original tangent.
struct PgFlatColumnScratch {
    // A buffer is returned here only after its last consumer. Destroy the
    // rationals immediately so no old limbs are live during the next call.
    using Column = core::PlannedBuffer<PgCartesianExactPosition>;
    static void recycle(Column& storage, Column&& finished) {
        for (auto& triple : finished.values())
            triple = {};
        storage = std::move(finished);
    }
    Column native, transformed, action, reduced;
    struct Row {
        Integer direction, sum;
    };
    core::PlannedBuffer<Row> rows;
    PgFlatLowerView lower;
    bool inspected = false;
    Integer denominator = 1;
    std::uint64_t numerator_bits = 0;
};
} // namespace uvlas::structure::detail
