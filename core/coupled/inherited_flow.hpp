#pragma once
#include "coupled/static_newton.hpp"
#include "structure/pg_initial_points.hpp"

namespace uvlas::coupled::j1 {
// Compatibility at t=0 only. This is not a time stencil. In particular,
// one prescribed age interval does not define a three-point age derivative.
// Equilibrium closure gives identical strengths down each strip. Their
// free-row age derivatives vanish. The attached strength remains T GammaDot
// in the implicit block, never an extra prescribed derivative.
struct FixedAgeRates {
    // Age-major, span-minor, including the structural rate at age zero.
    structure::PgValues velocity;
    // Only conversion of X into the stored two words. Does not bound
    // truncation of the age derivative or error of the startup step.
    structure::Rational free_conversion;
    // W-P1 residual input. Bound columns precede independent downstream
    // columns. Only the attached endpoint aliases the bound circulation.
    std::vector<aero::detail::FaceTrace> traces;
    std::vector<aero::detail::Strength> strengths;
    std::vector<aero::detail::Motion> motions;
    structure::Rational speed_conversion;
};
enum class Inheritance { FixedAge, Material };
struct InheritedFlow {
    structure::PgFixedInitial state;
    transfer::Prepared wing;
    aero::detail::RetainedRows flow;
    Conditions conditions;
    std::optional<FixedAgeRates> fixed_age;
};
[[nodiscard]] numeric::Result<InheritedFlow>
inherit_prescribed(const structure::shell::PlateTrial&, const Equilibrium&,
                   std::uint64_t next_trial, std::span<const structure::PgPatchIncrement>,
                   std::span<const structure::PgInitialPoint>, const Limits&,
                   const std::stop_token& stop = {}, Inheritance = Inheritance::FixedAge) noexcept;
// Keep the entire released material sheet. Fixed-age derivatives for a
// prescribed translation do not apply to induced transport.
[[nodiscard]] numeric::Result<InheritedFlow>
inherit_free_material(const structure::shell::PlateTrial&, const FreeEquilibrium&,
                      std::uint64_t next_trial, std::span<const structure::PgPatchIncrement>,
                      std::span<const structure::PgInitialPoint>, const Limits&,
                      const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
