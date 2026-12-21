#pragma once
#include "io/checked_case.hpp"
#include "io/prepare_static_plate.hpp"

namespace uvlas::io {
// The local Cartesian solver uses the actual PG basis. The rigid transform
// belongs to the loaded model, not to the displacement or the applied force.
struct TractionPlate {
    PreparedStaticPlate local;
    structure::PgFrame world;
    structure::shell::EndTraction traction;
    std::uint64_t load, boundary;
};
[[nodiscard]] numeric::Result<TractionPlate>
prepare_traction_plate(const CheckedCase&, const InputDocument&, StaticPlateLimits,
                       const PlatePreparationLimits&, ExternalLimits, DocumentBudget&,
                       std::stop_token, std::optional<StaticPlateIssue>&) noexcept;
namespace plate_detail {
[[nodiscard]] numeric::Result<void> check_surface(const CheckedCase&, const PlateFields&,
                                                  ExternalLimits, DocumentBudget&,
                                                  std::stop_token) noexcept;
}
} // namespace uvlas::io
