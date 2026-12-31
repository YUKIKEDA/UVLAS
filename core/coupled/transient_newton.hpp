#pragma once
#include "coupled/transient_j1.hpp"
#include "numeric/execution.hpp"
#include "numeric/gmres.hpp"

#include <atomic>
#include <memory>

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

// Same chart and forcing schedule throughout. Position directions are free
// coefficients; velocities are physical. Material rows follow parent ID order.
// Released excludes the attached TE trace (its direction is T delta Gamma).
struct StepVariation {
    TransientParent::Owner owner;
    structure::shell::PlateHistory current, earlier;
    std::vector<aero::detail::CirculationVariation> circulation, prior;
    std::vector<aero::detail::InitialRate> initial;
    std::vector<aero::detail::PastMotion> material;
    std::vector<aero::detail::BandVariation> released;
    aero::Position wind{};
};
struct StepLinearization {
    StepVariation next;
    TransientAction action; // combined current and history derivative
    transfer::Widths parent_mapping_error;
    structure::Rational maximum_scaled; // original force and transport rows including widths
    std::uint64_t products;
};
// Apply -F_new^-1 F_history on the growing material wake. This is a
// rectangular map, not a fixed-age equilibrium eigenvalue operator.
// Endpoint forcing is held fixed. The supplied primal point must already
// solve the same discrete equations within the endpoint tolerances.
[[nodiscard]] numeric::Result<StepLinearization>
apply_step_linearization(const TransientModel&, const TransientInput&, const StepVariation&,
                         const TransientControls&, const std::stop_token& stop = {},
                         numeric::ExecutionBudget* execution = nullptr) noexcept;
namespace step_detail {
struct Equilibrium;
}
// A single projected equilibrium, never a Krylov direction or a history
// derivative. Once populated, every subsequent application must match the
// same parent, trial and primal BDF2 data. Concurrent use is rejected.
class FixedAgeWorkspace final {
    std::atomic_flag busy_{};
    std::shared_ptr<step_detail::Equilibrium> prepared_;

public:
    // Drop a previous owner's retained factor and replay table before
    // admitting a new extraction on the same prepared history.
    [[nodiscard]] bool discard() noexcept {
        if (busy_.test_and_set())
            return false;
        prepared_.reset();
        busy_.clear();
        return true;
    }
    friend numeric::Result<StepLinearization>
    apply_fixed_age_linearization(const TransientModel&, const TransientInput&,
                                  const StepVariation&, aero::detail::FixedAge,
                                  const TransientControls&, const std::stop_token&,
                                  numeric::ExecutionBudget*, FixedAgeWorkspace*) noexcept;
};
// Apply the homogeneous full-history action at an exact fixed point. Input
// positions use the actual successive material IDs (birth epochs 1..R).
// The diagnostic action retains those IDs. Only next is rebound to the
// unchanged equilibrium owner, so it can be applied again without truncation.
[[nodiscard]] numeric::Result<StepLinearization> apply_fixed_age_linearization(
    const TransientModel&, const TransientInput&, const StepVariation&, aero::detail::FixedAge,
    const TransientControls&, const std::stop_token& stop = {},
    numeric::ExecutionBudget* execution = nullptr, FixedAgeWorkspace* = nullptr) noexcept;
} // namespace uvlas::coupled::j1
