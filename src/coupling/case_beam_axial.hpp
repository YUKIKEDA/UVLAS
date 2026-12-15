#pragma once

#include "case_beam_reference.hpp"
#include "structure/pg_reference_polynomials.hpp"

namespace uvlas::coupling::detail {
inline void accumulate_chain_cuts(std::span<structure::ExactRational> values,
                                  structure::detail::ReferenceArithmetic& math) {
    // The first slot contains the total external load; cut i is at i + 1.
    for (std::size_t n = values.size(); n > 1; --n)
        values[n - 2] = math.add(values[n - 2], values[n - 1]);
}

inline structure::ExactRational axial_right(const CaseBeamReferenceData& ref,
                                            const structure::ExactRational& cut,
                                            const structure::ExactRational& left,
                                            structure::detail::ReferenceArithmetic& math) {
    // Exact material integral of N / K_11 with a fixed relative rotation.
    auto right = math.add(left, math.div(math.mul(cut, ref.material_length_metres),
                                         ref.section.stiffness[0].rational));
    const auto length = math.mul(ref.material_length_metres, ref.arc_scale);
    if (math.add(length, math.sub(right, left)).sign() <= 0)
        structure::detail::partition_fail(core::FailureCode::GeometryInvalid);
    return right;
}
} // namespace uvlas::coupling::detail
