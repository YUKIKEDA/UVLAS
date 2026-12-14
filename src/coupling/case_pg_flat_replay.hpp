#pragma once

#include "case_pg_flat_trial.hpp"
#include "structure/pg_flat_reduction.hpp"

namespace uvlas::coupling::detail {

struct CasePgFlatReplayLimits {
    CasePgChartLimits chart;
    CasePgLateralTractionAccuracy accuracy;
    CasePgLateralTractionLimits traction;
    CasePgFlatTrialLimits trial;
    structure::detail::PgFlatReductionLimits reduction;
    std::uint64_t maximum_stiffness_entries{};
};

struct CasePgFlatReplayBoundary {
    void* state;
    core::Result<void> (*before_tangent)(void*) noexcept;
};

struct CasePgFlatReplayState {
    const CasePgChart& chart;
    const CasePgFlatPreparedPatch& patch;
    const CasePgFlatIterate& seed;
    structure::detail::PgFlatReducedSystem system;
};

/// Stable storage for the parents of the initial physical linearization.
/// Keep this owner and the SI Case alive until the last borrowed trial is released.
class CasePgFlatReplay {
public:
    CasePgFlatReplay() noexcept = default;
    CasePgFlatReplay(const CasePgFlatReplay&) = delete;
    CasePgFlatReplay& operator=(const CasePgFlatReplay&) = delete;

    /// The Gram rule is explicit. Material and traction quadratures come from the Case.
    /// Once a state is published a second preparation cannot invalidate its parents.
    [[nodiscard]] core::Result<CasePgFlatReplayState>
    prepare(const io::SiCase&, const CasePgRuleBinding&, const CasePgFlatReplayLimits&,
            core::NumericalGeneration, core::Workspace&, core::ResourcePlan&,
            const CasePgFlatReplayBoundary* = nullptr) & noexcept;

private:
    std::optional<CasePgChart> chart_;
    std::optional<CasePgFlatPreparedPatch> patch_;
    std::optional<CasePgFlatIterate> seed_;
};
} // namespace uvlas::coupling::detail
