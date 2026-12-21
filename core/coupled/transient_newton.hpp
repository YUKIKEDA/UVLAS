#pragma once
#include "coupled/transient_j1.hpp"
#include "numeric/execution.hpp"
#include "numeric/gmres.hpp"

namespace uvlas::coupled::j1 {
struct TransientSeed {
    TransientParent::Owner parent;
    transfer::Key key;
    structure::PgChartInput position, load;
    std::span<const aero::detail::MaterialPosition> positions;
    aero::Position wind, origin;
};
struct TransientControls {
    TransientLimits endpoint;
    numeric::KrylovBudget linear;
    double force_tolerance, linear_fraction;
    unsigned iterations, line_trials;
};
struct TransientStep {
    TransientAction endpoint;
    structure::PgValues free_position, free_velocity;
    std::vector<double> fractions;
    std::uint64_t products;
};
// Local endpoint solve only. The caller owns time-step acceptance and publication.
// The seed key starts a contiguous range of trial identities.
// A shared execution budget charges each started outer Newton correction,
// including failed attempts. A balanced seed, Krylov products and line
// trials never consume outer iterations. Resume only at accepted steps.
[[nodiscard]] numeric::Result<TransientStep>
solve_transient(const TransientModel&, const TransientSeed&, const TransientControls&,
                const std::stop_token& stop = {},
                numeric::ExecutionBudget* execution = nullptr) noexcept;
} // namespace uvlas::coupled::j1
