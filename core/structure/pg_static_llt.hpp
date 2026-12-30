#pragma once
#include "structure/pg_stiffness.hpp"

namespace uvlas::structure::shell {
struct PlateLinear {
    Rational absolute, relative, backward; // infinity norm, physical force units
    std::uint64_t bytes;
};
struct PlateCorrection {
    PgValues values;
    Rational residual, backward;
    std::uint64_t nonzeros, bytes;
};
// Solve K x = -g. The symmetric packed grid carries an absolute radius per
// entry. A separate shifted factor proves positivity for the entire enclosure.
[[nodiscard]] numeric::Result<PlateCorrection>
plate_correction(const PlateSystem&, std::span<const PgTriple> g, const PlateLinear&, PgTraceLimits,
                 const std::stop_token& = {}) noexcept;
} // namespace uvlas::structure::shell
