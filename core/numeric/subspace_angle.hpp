#pragma once
#include "numeric/mass_mac.hpp"

namespace uvlas::numeric {
enum class AngularUnit { Radians, Degrees };
struct AngleLimit {
    boost::multiprecision::cpp_rational magnitude;
    AngularUnit unit;
};
struct SubspaceLimits {
    SearchLimits search;
    std::uint64_t bits, matrix_bytes;
};
enum class AngleDecision { Within, Exceeds, Unresolved, RankDeficient };
// Test the largest principal angle for the supplied equal-size mode sets.
// A pass covers only the two observed displacement subspaces.
[[nodiscard]] Result<AngleDecision> subspace_angle(std::span<const MassField> previous,
                                                   std::span<const MassField> current,
                                                   const AngleLimit&, SubspaceLimits,
                                                   const std::stop_token& = {}) noexcept;
} // namespace uvlas::numeric
