#pragma once
#include "coupled/static_newton.hpp"
#include "structure/pg_initial_points.hpp"

namespace uvlas::coupled::j1 {
// Compatibility at t=0 only. This is not a time stencil. In particular,
// one prescribed age interval does not define a three-point age derivative.
struct InheritedFlow {
    structure::PgFixedInitial state;
    transfer::Prepared wing;
    aero::detail::RetainedRows flow;
    Conditions conditions;
};
[[nodiscard]] numeric::Result<InheritedFlow>
inherit_prescribed(const structure::shell::PlateTrial&, const Equilibrium&,
                   std::uint64_t next_trial, std::span<const structure::PgPatchIncrement>,
                   std::span<const structure::PgInitialPoint>, const Limits&,
                   const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
