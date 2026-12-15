#pragma once

#include "exact_polynomial_detail.hpp"
#include "pg_reference_arithmetic.hpp"

namespace uvlas::structure::detail {

// Only private coefficients are overwritten. Both arithmetic calls
// retain their own operand checks, work charges and result width limits.
inline void accumulate_exact_product(ReferenceArithmetic& math, ExactRational& sum,
                                     const ExactRational& a, const ExactRational& b,
                                     ExactRational& product) {
    math.charge();
    product = partition_take(ExactFactory::product(a, b, math.leaf_limits, math.plan, product));
    math.charge();
    sum =
        partition_take(ExactFactory::sum_or_copy(sum, &product, math.leaf_limits, math.plan, &sum));
    ExactFactory::retire(product);
}

} // namespace uvlas::structure::detail
