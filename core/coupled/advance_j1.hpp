#pragma once
#include "coupled/recovery_j1.hpp"

namespace uvlas::coupled::j1 {
// All forcing is evaluated by the caller at parent time + model step.
struct AdvanceInput {
    TransientParent::Owner parent;
    structure::PgChartInput load; // full Cartesian external force
    aero::Position wind, origin;
};
struct AdvanceLimits {
    TransientControls solve;
    numeric::Index max_unknowns;   // recovery KKT
    structure::PgTraceLimits work; // separate budgets for prediction and recovery
    structure::Rational acceleration_gap;
};
struct StepPrediction {
    transfer::Key key;
    structure::PgValues position; // free coordinates
    std::vector<aero::detail::MaterialPosition> positions;
};
[[nodiscard]] numeric::Result<StepPrediction>
predict_transient(const TransientModel&, const AdvanceInput&, const AdvanceLimits&,
                  const std::stop_token& stop = {}) noexcept;
struct AcceptedStep {
    TransientStep step;
    RecoveredEndpoint recovered;
};
// One fixed interval. The reduced force including widths, transport,
// nonpenetration and field widths must meet the solve tolerances.
// Additionally require exact kinematics, recovered original balance and
// constraints, and |a_bal - D_h v| <= acceleration_gap componentwise.
// Publish only the complete value. The caller retains the previous
// result on any failure and owns whole-Case budgets and state changes.
// Pass the same execution clock and cumulative counter through every
// interval, including retries. Restore the saved record before replay.
[[nodiscard]] numeric::Result<AcceptedStep>
advance_transient(const TransientModel&, const AdvanceInput&, const AdvanceLimits&,
                  const std::stop_token& stop = {},
                  numeric::ExecutionBudget* execution = nullptr) noexcept;
} // namespace uvlas::coupled::j1
