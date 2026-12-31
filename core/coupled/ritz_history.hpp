#pragma once
#include "coupled/scaled_history.hpp"
#include "numeric/arnoldi.hpp"

namespace uvlas::coupled::j1 {
// Synchronous borrowed inputs. Keep coefficients and arrays immutable for
// the whole extraction. The owner advances the live stamp on any change.
struct HistoryView {
    const TransientModel& model;
    const TransientInput& endpoint;
    aero::detail::FixedAge window;
    const HistoryScaling& scales;
    const TransientControls& controls;
    const numeric::EigenStamp& live;
    numeric::ExecutionBudget* execution;
    // Share only the implicit fixed point with subsequent physical actions.
    // Its owner keeps the workspace alive throughout the extraction.
    FixedAgeWorkspace* workspace{};
};
class RitzHistory final : public numeric::ScaledAction {
public:
    explicit RitzHistory(HistoryView view, double rounding_limit) noexcept
        : view_(view), frozen_(view.live), limit_(rounding_limit) {}
    [[nodiscard]] numeric::EigenStamp stamp() const noexcept override {
        return view_.live;
    }
    [[nodiscard]] std::size_t order() const noexcept override {
        return view_.scales.diagonal.size();
    }
    [[nodiscard]] numeric::Result<void> apply(std::span<const double>, std::span<double>,
                                              const std::stop_token&) const noexcept override;

private:
    HistoryView view_;
    numeric::EigenStamp frozen_;
    double limit_;
    mutable FixedAgeWorkspace reusable_;
};
} // namespace uvlas::coupled::j1
