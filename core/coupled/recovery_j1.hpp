#pragma once
#include "coupled/transient_newton.hpp"

namespace uvlas::coupled::j1 {
struct RecoveryLimits {
    TransientLimits transient;
    numeric::Index max_unknowns;
    structure::PgTraceLimits work;
    // Componentwise absolute limits in m/s, N (including reduced
    // force uncertainty), and m/s^2. Zero requests exact equality.
    structure::Rational kinematic, force, acceleration_gap;
};
struct RecoveredEndpoint {
    TransientParent::Owner candidate;
    structure::PgValues total_force, force_width; // applied, excluding support
    structure::Rational internal_width{}; // original internal force, separate from applied force
    structure::PgValues a_bal, dh_v, difference; // a_bal - D_h v
    structure::PgValues lambda_bal, support;     // physical support = -C^T lambda_bal
    std::vector<aero::detail::EndpointRow> rows; // retained D_h Gamma and flow residual
};
// Fixed affine supports and undamped DynamicPlate. Check a converged
// action before publication. Do not advance history or resolve the flow.
// The KKT uses the retained centers; force widths are not bounds on a_bal.
[[nodiscard]] numeric::Result<RecoveredEndpoint>
recover_endpoint(const TransientModel&, const TransientInput&, const TransientAction&,
                 const RecoveryLimits&, const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<RecoveredEndpoint>
recover_step(const TransientModel&, const TransientSeed&, const TransientStep&,
             const RecoveryLimits&, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
