#pragma once
#include "coupled/static_j1.hpp"

#include <optional>

namespace uvlas::aero::detail {
class FixedScatterTerms;
}
namespace uvlas::coupled::j1 {
struct AgeBalance {
    // Ordered by increasing age then span. Velocity includes the TE at age zero.
    // Residual and width in m/s start at age one and refer to stored coordinates.
    structure::PgValues velocity, velocity_width, residual, width;
    aero::detail::P1Usage usage;
};
struct AgePoint {
    aero::PointId id;
    aero::Position current;
};
[[nodiscard]] numeric::Result<std::vector<AgePoint>>
seed_free(const structure::shell::PlateTrial&, structure::PgChartInput, const Conditions&,
          const Limits&, const std::stop_token& stop = {}) noexcept;
struct FreeCandidate {
    Candidate value;
    AgeBalance age;
};
// Absolute downstream positions, age-major then span. The plate owns the TE.
[[nodiscard]] numeric::Result<FreeCandidate>
evaluate_free(const structure::shell::PlateTrial&, structure::PgChartInput, const Conditions&,
              std::span<const AgePoint>, const TangentLimits&,
              const std::stop_token& stop = {}) noexcept;
struct FreeAction {
    Linearization coupled;
    AgeBalance transport_derivative;
};
// Coordinates and increments are absolute. Only the TE follows the plate.
[[nodiscard]] numeric::Result<FreeAction>
linearize_free(const structure::shell::PlateTrial&, structure::PgChartInput, Direction,
               const Conditions&, std::span<const AgePoint>, std::span<const AgePoint>,
               const TangentLimits&, const std::stop_token& stop = {},
               const aero::Position& delta_wind = {}) noexcept;
namespace detail {
struct StaticAgeReplay {
    aero::detail::FixedScatterTerms& terms;
    std::optional<std::uint64_t> populate_bytes;
};
[[nodiscard]] numeric::Result<AgeBalance>
age_action(const aero::detail::WingSolution&, const Conditions&, const TangentLimits&,
           std::span<const aero::detail::PointVariation>,
           std::span<const aero::detail::WingRowVariation>, const std::stop_token&,
           const aero::Position& delta_wind = {}) noexcept;
[[nodiscard]] numeric::Result<AgeBalance>
age_action(const aero::detail::WingSolution&, const Conditions&, const TangentLimits&,
           std::span<const aero::detail::PointVariation>,
           std::span<const aero::detail::WingRowVariation>, const std::stop_token&,
           const aero::Position& delta_wind, StaticAgeReplay) noexcept;
} // namespace detail
// J1 steady free-transport block for a structured closed wing trial.
// Use the bound solution on that trial, including its actual wake geometry.
// The resulting imbalance is not a certificate of coupled convergence.
[[nodiscard]] numeric::Result<AgeBalance>
free_age_balance(const aero::detail::WingSolution&, const Conditions&, const TangentLimits&,
                 const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
