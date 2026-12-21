#pragma once

#include "case_pg_flat_equilibrium.hpp"
#include "case_pg_flat_trial.hpp"
#include "io/visualization_series.hpp"
#include "structure/pg_flat_correction.hpp"
#include "structure/pg_flat_reduction.hpp"

namespace uvlas::io::detail {
class ReferencedCase;
}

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

/// The initial reduced system is constructed only by the replay owner.
/// Rebinding a restored RHS cannot replace the tangent, chart or seed.
class CasePgFlatReplayState {
public:
    CasePgFlatReplayState(CasePgFlatReplayState&&) noexcept = default;
    CasePgFlatReplayState(const CasePgFlatReplayState&) = delete;
    CasePgFlatReplayState& operator=(const CasePgFlatReplayState&) = delete;
    CasePgFlatReplayState& operator=(CasePgFlatReplayState&&) = delete;

    const CasePgChart& chart;
    const CasePgFlatPreparedPatch& patch;
    const CasePgFlatIterate& seed;

    [[nodiscard]] const structure::detail::PgFlatReducedSystem& system() const& noexcept {
        return system_;
    }
    [[nodiscard]] const structure::detail::PgFlatReducedSystem& system() const&& = delete;
    [[nodiscard]] core::Result<void> restore_rhs(numerics::PrecisionBuffer<double>&&,
                                                 const std::stop_token&) & noexcept;

private:
    friend class CasePgFlatReplay;
    friend class CaseFlatCheckpointGroups;
    CasePgFlatReplayState(const CasePgChart& owner, const CasePgFlatPreparedPatch& prepared,
                          const CasePgFlatIterate& original,
                          structure::detail::PgFlatSparseTangent&& tangent,
                          structure::detail::PgFlatReducedSystem&& reduced,
                          const CasePgFlatReplayLimits& limits,
                          structure::ExactRational&& width) noexcept
        : chart(owner),
          patch(prepared),
          seed(original),
          tangent_(std::move(tangent)),
          system_(std::move(reduced)),
          trial_(limits.trial),
          traction_(limits.traction),
          reduction_(limits.reduction),
          stiffness_entries_(limits.maximum_stiffness_entries),
          fraction_bits_(limits.accuracy.sum_fraction_bits),
          sum_mode_(limits.accuracy.sum_mode),
          width_(std::move(width)) {}
    structure::detail::PgFlatSparseTangent tangent_;
    structure::detail::PgFlatReducedSystem system_;
    CasePgFlatTrialLimits trial_;
    CasePgLateralTractionLimits traction_;
    structure::detail::PgFlatReductionLimits reduction_;
    std::uint64_t stiffness_entries_;
    std::uint32_t fraction_bits_;
    CasePgLateralTractionSumMode sum_mode_;
    structure::ExactRational width_;
    bool restored_{};
};

/// The first iteration is already charged when an authenticated RHS is restored.
/// Poll the same wall clock at each phase and charge only the next outer iteration.
struct CasePgFlatReplayAdmission {
    void* state;
    core::Result<void> (*check)(void*, bool next_iteration) noexcept;
};

enum class CasePgFlatSystemOrigin : std::uint8_t { Initial, Restored };

/// Stable storage for the parents of the initial physical linearization.
/// Keep this owner and the SI Case alive until the last borrowed trial is released.
class CasePgFlatReplay {
public:
    CasePgFlatReplay() noexcept = default;
    CasePgFlatReplay(const CasePgFlatReplay&) = delete;
    CasePgFlatReplay& operator=(const CasePgFlatReplay&) = delete;

    /// Check the same reference, scales and observations without entering Newton.
    [[nodiscard]] core::Result<void> check_reference(const io::SiCase&, const CasePgRuleBinding&,
                                                     const CasePgFlatReplayLimits&,
                                                     const CasePgFlatEquilibriumLimits&,
                                                     core::Workspace&, core::ResourcePlan&,
                                                     const io::detail::ReferencedCase*) & noexcept;

    /// Caller verifies the SI request, acquired references and current environment before
    /// binding the immutable owner. The caller keeps it alive for the entire synchronous run.
    [[nodiscard]] core::Result<void> borrow_reference(const CasePgFlatReplay&) & noexcept;
    [[nodiscard]] core::Result<void> borrow_reference(const CasePgFlatReplay&&) & = delete;

    /// The Gram rule is explicit. Material and traction quadratures come from the Case.
    /// Once a state is published a second preparation cannot invalidate its parents.
    [[nodiscard]] core::Result<CasePgFlatReplayState>
    prepare(const io::SiCase&, const CasePgRuleBinding&, const CasePgFlatReplayLimits&,
            core::NumericalGeneration, core::Workspace&, core::ResourcePlan&,
            const CasePgFlatReplayBoundary* = nullptr,
            const io::detail::ReferencedCase* = nullptr) & noexcept;

    [[nodiscard]] core::Result<CasePgFlatEquilibriumOutcome>
    solve(const io::SiCase&, CasePgFlatReplayState&&, const CasePgFlatEquilibriumLimits&,
          CasePgFlatSystemOrigin, CasePgFlatReplayAdmission, core::Workspace&,
          core::ResourcePlan&) & noexcept;

    [[nodiscard]] core::Result<io::detail::VisualizationSeries>
    visualize(const io::SiCase&, const CasePgFlatEquilibriumAccepted&,
              const structure::PgReferenceLimits&, core::ResourcePlan&) const noexcept;

private:
    /// Build and check the physical reference configuration without entering Newton.
    [[nodiscard]] core::Result<void>
    prepare_reference(const io::SiCase&, const CasePgRuleBinding&, const CasePgFlatReplayLimits&,
                      core::Workspace&, core::ResourcePlan&,
                      const io::detail::ReferencedCase*) & noexcept;

    [[nodiscard]] const CasePgFlatReplay& reference_owner() const noexcept {
        return retained_ ? *retained_ : *this;
    }
    const CasePgFlatReplay* retained_{};
    bool checked_{};
    std::optional<CasePgChart> chart_;
    std::optional<CasePgFlatPreparedPatch> patch_;
    std::optional<CasePgFlatIterate> seed_;
};

/// Build the static linear context and the generation ranges for the resumed
/// Newton loop. The algebraic consumer has static storage duration.
[[nodiscard]] core::Result<CasePgFlatEquilibriumLinear>
flat_replay_linear(const io::SiCase&, const CasePgFlatReplayState&) noexcept;

/// Retain both correction words and check the original physical linear intervals.
/// No nonlinear acceptance or additional consumer observations are implied.
[[nodiscard]] core::Result<structure::detail::PgFlatNewtonCorrection>
solve_flat_replay_correction(const io::SiCase&, const CasePgFlatReplayState&,
                             const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
