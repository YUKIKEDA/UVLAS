#pragma once
#include "aero/wake.hpp"

namespace uvlas::aero::detail {
// J1-D03, growing material coordinates only. The right derivative of
// induced velocity (m/s^2) from the newborn strip at a single target.
// Structural TE velocities (m/s) follow WakeGrowth::front() order.
// Older sheets move separately at frozen strength. This term multiplies
// the current signed trace, never the circulation derivative.
struct BirthLimits {
    std::uint64_t edges;
    double acceleration_width;
};
[[nodiscard]] numeric::Result<TransportVector>
material_birth_rate(const WakeGrowth&, Position target, std::span<const Motion> trailing_motion,
                    BirthLimits, std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
