#pragma once

#include "wake_strength_transition.hpp"

#include <uvlas/numerics/gmres_solve.hpp>

namespace uvlas::coupling::detail {
struct WakePositionData;

/// Frozen material and induction packets for a joint circulation/position
/// solve with fixed parent, fixed wing motion and fixed known-flow parameters.
/// Circulation comes first in physical-face order, then XYZ in release order.
/// Only the projected packet centres enter the linear system. The nonlinear
/// caller must still evaluate the original nonpenetration and transport rows.
class WakePositionAction final : public numerics::linear::GmresOperator,
                                 public numerics::linear::FixedPreconditioner {
public:
    WakePositionAction(WakePositionAction&&) noexcept;
    WakePositionAction& operator=(WakePositionAction&&) noexcept;
    WakePositionAction(const WakePositionAction&) = delete;
    WakePositionAction& operator=(const WakePositionAction&) = delete;
    ~WakePositionAction() override;
    [[nodiscard]] static core::Result<WakePositionAction>
    prepare(const DiscreteNonpenetrationInput&, const DiscreteKnownFlowInput&,
            const DiscreteKnownLoads&, const WakeMaterialTransition&, const WakeTransportClock&,
            const FreeWakeTrialLimits&, numerics::linear::FixedPreconditionerIdentity,
            aero::detail::SharedP1Workspace&, aero::detail::LocalPacketWorkspace&,
            aero::detail::P1Workspace&, core::ResourcePlan&, const std::stop_token& = {}) noexcept;
    [[nodiscard]] core::Index order() const noexcept override;
    [[nodiscard]] numerics::linear::Context context() const noexcept override {
        return identity_.target;
    }
    [[nodiscard]] numerics::linear::FixedPreconditionerIdentity identity() const noexcept override {
        return identity_;
    }
    [[nodiscard]] core::Result<void> validate_frozen_state() const noexcept override;
    [[nodiscard]] core::Result<void> apply_word(std::span<const double>, std::span<double>,
                                                std::span<double>,
                                                std::span<double>) const noexcept override;
    [[nodiscard]] core::Result<void>
        absolute_action_lower(std::span<const double>, std::span<double>) const noexcept override;
    [[nodiscard]] core::Result<void> apply(std::span<const double>,
                                           std::span<double>) const noexcept override;

private:
    WakePositionAction(core::PlannedBuffer<WakePositionData>&&,
                       numerics::linear::FixedPreconditionerIdentity) noexcept;
    [[nodiscard]] core::Result<void> action(std::span<const double>, std::span<double>,
                                            std::span<double>, std::span<double>,
                                            bool lower) const noexcept;
    mutable core::PlannedBuffer<WakePositionData> data_;
    numerics::linear::FixedPreconditionerIdentity identity_;
};
} // namespace uvlas::coupling::detail
