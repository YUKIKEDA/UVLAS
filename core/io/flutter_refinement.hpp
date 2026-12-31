#pragma once
#include "io/flutter_fingerprints.hpp"
#include "io/flutter_loads.hpp"

namespace uvlas::io {
// Borrow the accepted point from FlutterTrack::points() and the corresponding
// prepared Case. Both endpoints may have the same local generation number.
struct RefinementPoint {
    const StaticInput& input;
    const FlutterSearch& search;
    const TrackedSpectrum& point;
    const StaticRunLimits& cfg;
    const coupled::j1::TransientControls& controls;
};
// Change exactly one parameter. Restart fingerprints retain all four.
enum class RefinementAxis { Step, Duration, RequestedRoots, KrylovDimension };
[[nodiscard]] constexpr bool extraction_axis(RefinementAxis axis) noexcept {
    return axis == RefinementAxis::RequestedRoots || axis == RefinementAxis::KrylovDimension;
}
namespace flutter_detail {
[[nodiscard]] numeric::Result<void> same_refinement_problem(RefinementPoint, RefinementPoint,
                                                            structure::PgTraceLimits,
                                                            checkpoint_detail::RequirementLimits,
                                                            const std::stop_token&,
                                                            RefinementAxis) noexcept;
}
struct RefinementMatch {
    std::vector<numeric::RootGroup> groups; // reference = coarse, observed = fine
    std::vector<numeric::AngleDecision> angles;
};
// Use physical displacement in the common PG basis. Extraction studies
// may supply equal-size subsets of unequal spectra. All returned indices
// refer to the original spectra. Omitted roots remain unqualified.
[[nodiscard]] numeric::Result<RefinementMatch>
compare_displacements(RefinementPoint coarse, RefinementPoint fine, structure::PgTraceLimits,
                      checkpoint_detail::RequirementLimits, numeric::SubspaceLimits,
                      const std::stop_token& = {}, RefinementAxis = RefinementAxis::Step,
                      const numeric::RootGroup* selection = nullptr) noexcept;
// All combinations inside each displacement group, including ambiguous
// pairs. A missing phase means a zero multiplier or an equidistant alias.
// No uniqueness or physical qualification follows from a relative turn.
struct RelativePhase {
    std::size_t group, coarse, fine;
    std::optional<numeric::StepPhase> phase;
    std::optional<numeric::RateInterval> growth_difference; // absent only at zero
};
struct StepComparison {
    RefinementMatch displacement;
    std::vector<RelativePhase> pairs;
    struct Source {
        FlutterTrial trial;
        numeric::EigenStamp stamp;
        // A generation can hold several eigenvectors, even at a repeated root.
        std::vector<SourceDigest> identities;
    };
    Source coarse_source, fine_source;
    RefinementAxis axis;
    // Reuse the accepted point records only while evaluating this one
    // alternative. No load matrix or borrowed storage survives this call.
    [[nodiscard]] numeric::Result<LoadComparison>
    loads(const TrackedSpectrum& coarse, const TrackedSpectrum& fine, std::size_t pair_index,
          structure::PgTraceLimits, const std::stop_token& = {}) const noexcept;
};
// Even when all four angles pass, sharing a group does not imply that
// this particular pair meets the individual MAC threshold.
// Borrow the unmodified output of compare_steps and the same accepted
// spectra. Group membership is diagnostic only, including for singletons.
struct StepChoice {
    const StepComparison& comparison;
    std::size_t pair;
};
// Changes are successive signed differences on a common branch. They
// describe three observations only, not convergence or an uncertainty bound.
enum class ChangeTrend {
    Unresolved,
    Unchanged,
    Settled,
    Departed,
    Reversed,
    Shrinking,
    Equal,
    Growing
};
struct RefinementTrend {
    ChangeTrend growth, angular_frequency;
    // Lift the first two levels relative to the final principal branch.
    struct Lifts {
        int first, middle;
    };
    std::optional<Lifts> turns;
};
// Both choices must refer to the same candidate of the same middle solve.
// Call for each admissible path. Never assign a mode ID from the trend.
[[nodiscard]] numeric::Result<RefinementTrend>
compare_three_levels(StepChoice first, StepChoice second, const TrackedSpectrum& coarse,
                     const TrackedSpectrum& middle, const TrackedSpectrum& fine,
                     structure::PgTraceLimits, const std::stop_token& = {}) noexcept;
struct ModeGroupEvidence {
    std::size_t group, reference_count, observed_count;
    numeric::AngleDecision angle;
};
struct SpeedLink {
    ModeGroupEvidence displacement;
    LoadComparison loads;
};
struct RefinementEdge {
    ModeGroupEvidence parent, child;
    // Absent for a missing speed group, a zero or equally close aliases.
    std::optional<numeric::PhaseLoop> phase{};
    std::optional<SpeedLink> coarse{}, fine{};
};
struct AcceptedPair {
    const TrackedSpectrum& coarse;
    const TrackedSpectrum& fine;
};
[[nodiscard]] numeric::Result<RefinementEdge>
compare_speed_edge(StepChoice parent, AcceptedPair from, StepChoice child, AcceptedPair to,
                   structure::PgTraceLimits, const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<StepComparison>
compare_steps(RefinementPoint coarse, RefinementPoint fine, structure::PgTraceLimits,
              checkpoint_detail::RequirementLimits, numeric::SubspaceLimits,
              const std::stop_token& = {}, RefinementAxis = RefinementAxis::Step,
              const numeric::RootGroup* selection = nullptr) noexcept;
} // namespace uvlas::io
