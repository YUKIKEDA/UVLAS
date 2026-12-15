#pragma once
#include "pg_rank_storage.hpp"
#include "pg_reference_arithmetic.hpp"

namespace uvlas::structure::detail {
inline void check_native_width(std::uint64_t width, std::uint64_t cap) {
    if (width > cap) {
        core::FailureDetails details;
        details.resources = core::ResourceUsage{core::ResourceKind::Bits, width, cap};
        throw PartitionAbort{
            {core::FailureCode::ResourceExceeded, core::Operation::EvaluateStructure, details}};
    }
}

inline void include_denominator(Integer& common, const ExactRational& value,
                                ReferenceArithmetic& math) {
    if (value.sign() == 0)
        return;
    math.charge(3);
    check_native_width(value.denominator_bits(), math.limits.algebra.maximum_work_bits);
    const auto d = rank_copy_integer<Integer>(ExactFactory::value(value).backend().denom());
    if (common % d == 0)
        return;
    const Integer factor = d / boost::multiprecision::gcd(common, d);
    check_native_width(partition_add(rank_bits(common), rank_bits(factor)),
                       math.limits.algebra.maximum_work_bits);
    common *= factor;
}

inline Integer scale_native(const Integer& common, const ExactRational& value,
                            ReferenceArithmetic& math) {
    if (value.sign() == 0)
        return {};
    math.charge(2);
    const auto& raw = ExactFactory::value(value).backend();
    const Integer quotient = common / rank_copy_integer<Integer>(raw.denom());
    check_native_width(partition_add(rank_bits(quotient), value.numerator_bits()),
                       math.limits.algebra.maximum_work_bits);
    return quotient * rank_copy_integer<Integer>(raw.num());
}

inline ExactRational reduced_integer(Integer total, Integer denominator, ReferenceArithmetic& math,
                                     ExactRational* spare = nullptr) {
    if (total == 0)
        return {};
    // Normalize once. Compare the reduced fraction with the value limit,
    // since the shared denominator can be much wider before cancellation.
    math.charge(3);
    const Integer divisor = boost::multiprecision::gcd(rank_abs(total), denominator);
    total /= divisor;
    denominator /= divisor;
    check_native_width(std::max(rank_bits(total), rank_bits(denominator)),
                       math.leaf_limits.maximum_value_bits);
    return rank_exact(RankFraction<Integer>{std::move(total), std::move(denominator)},
                      math.leaf_limits, math.plan, spare);
}

} // namespace uvlas::structure::detail
