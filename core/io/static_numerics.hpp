#pragma once
#include "io/static_plate.hpp"
#include "numeric/execution.hpp"
#include "structure/pg_plate_integration.hpp"

namespace uvlas::io {
struct StaticAeroScales {
    Rational circulation, wake_strength, aero_residual;
    structure::PgTriple wake_position, transport_residual;
};
struct StaticScales {
    structure::PgTriple shell_position, force_balance;
    std::optional<structure::PgTriple> structural_velocity;
    std::optional<StaticAeroScales> aero;
    structure::PgTriple constraint_position, reaction_force, reaction_moment;
    Rational multiplier_work;
};
struct StaticNumerics {
    InputDocument::Identity source, requirements;
    structure::shell::PlateRuleSpec primary, independent;
    unsigned maximum_subdivisions;
    Rational quadrature_absolute, quadrature_relative;
    unsigned maximum_iterations, maximum_line_searches;
    Rational absolute, relative, correction, minimum_step;
    StaticScales scales;
    numeric::ExecutionLimit execution{};
};
// FD-10 structural quadrature, Newton policy and primary SI scales for
// the clamped static plate. No layout expansion or tolerance projection.
// Degree sufficiency is decided by PlateIntegration on the prepared basis.
[[nodiscard]] numeric::Result<StaticNumerics>
read_static_numerics(const FieldCatalog&, const StaticPlate&, ExactLimits each,
                     std::uint64_t actions, DocumentBudget&, std::stop_token,
                     std::optional<std::int64_t>& node) noexcept;
} // namespace uvlas::io
