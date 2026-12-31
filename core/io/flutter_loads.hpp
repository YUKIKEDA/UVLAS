#pragma once
#include "io/flutter_track.hpp"

namespace uvlas::io {
struct LoadInterval {
    Rational lower, upper;
};
struct LoadTransfer {
    LoadInterval real, imag;
};
struct LoadChannel {
    // Absent if either load can vanish. The phase-sensitive quotient
    // additionally requires nonzero endpoint displacement overlap.
    std::optional<LoadInterval> mac;
    std::optional<LoadTransfer> transfer;
};
struct LoadComparison {
    LoadChannel force, moment;
};
// On demand, for one candidate pair from an already checked displacement
// group. This does not compare Case fingerprints or impose an acceptance
// criterion. Both displacements must use the same PG basis and mass law.
[[nodiscard]] numeric::Result<LoadComparison>
compare_endpoint_loads(const TrackedSpectrum&, std::size_t, const TrackedSpectrum&, std::size_t,
                       structure::PgTraceLimits, const std::stop_token& = {}) noexcept;
namespace flutter_detail {
[[nodiscard]] numeric::Result<LoadComparison>
compare_endpoint_loads(const CheckedMode&, numeric::MassField, const CheckedMode&,
                       numeric::MassField, structure::PgTraceLimits,
                       const std::stop_token& = {}) noexcept;
}
} // namespace uvlas::io
