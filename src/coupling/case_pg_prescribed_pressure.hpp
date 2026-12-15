#pragma once

#include "aero/local_geometry_packet.hpp"
#include "case_pg_chart.hpp"

#include <uvlas/structure/pg_boundary_tangents.hpp>

namespace uvlas::coupling::detail {

class PgAeroTrial;

struct CasePgPressurePoint {
    structure::PgBoundaryPositionPoint location;
    const structure::ExactRational& pascals;
    const structure::ExactRational& weight; ///< Positive weight in the two boundary coordinates.
};

struct CasePgPressureLimits {
    const structure::PgReferenceLimits& reference;
    double derivative_error;
    double force_error_newtons;
    std::uint64_t maximum_rational_bits, maximum_interval_steps;
};

struct CasePgPressureDirection {
    structure::PgPreparedPatchIdentity patch;
    structure::PgCartesianWords metres;
};

struct CasePgPressureForce {
    structure::PgPreparedPatchIdentity patch;
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>> newtons;
    core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>> directional_newtons;
    structure::PgReferenceCallInfo reference_work;
    std::uint64_t interval_steps;
};

/// Check the Case declaration against a supplied face rule before evaluating
/// either the force alone or the force and its configuration derivative.
[[nodiscard]] core::Result<CasePgPressureForce>
evaluate_case_pg_startup_pressure(const io::SiCase&, const CasePgMaterialPatch&,
                                  const case_clock_detail::Grid&, const PgAeroTrial&,
                                  std::span<const CasePgPressurePoint>,
                                  std::optional<CasePgPressureDirection>,
                                  const CasePgPressureLimits&, core::ResourcePlan&) noexcept;

/// Evaluate an already selected finite rule of prescribed pressure on physical
/// material faces of the same Case and original placement as the bare trial.
[[nodiscard]] core::Result<CasePgPressureForce>
evaluate_case_pg_prescribed_pressure(const CasePgMaterialPatch&, const PgAeroTrial&,
                                     std::span<const CasePgPressurePoint>,
                                     std::optional<CasePgPressureDirection>,
                                     const CasePgPressureLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
