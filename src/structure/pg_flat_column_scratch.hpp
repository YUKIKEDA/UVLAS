#pragma once
#include "exact_polynomial_detail.hpp"

namespace uvlas::structure::detail {
// Private to one reduction of one immutable original tangent.
struct PgFlatColumnScratch {
    struct Row {
        Integer direction, sum;
    };
    core::PlannedBuffer<Row> rows;
    bool inspected = false;
    Integer denominator = 1;
    std::uint64_t numerator_bits = 0;
};
} // namespace uvlas::structure::detail
