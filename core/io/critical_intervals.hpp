#pragma once
#include "io/flutter_queue.hpp"
#include "numeric/multiplier_rates.hpp"
#include "numeric/subspace_angle.hpp"

namespace uvlas::io {
struct GrowthObservation {
    numeric::MultiplierRates rates;
    std::optional<Rational> uncertainty; // independent total Ug, never the Case allowance
    bool eligible{};                     // separately qualified physical oscillatory representative
};
struct GrowthLink {
    numeric::RootGroup group;
    numeric::AngleDecision angle;
    bool confirmed{}; // independent checks beyond displacement MAC and angle
};
struct GrowthPoint {
    FlutterTrial trial;
    std::vector<GrowthObservation> roots;
    std::vector<GrowthLink> from_parent;
};
struct GrowthEndpoint {
    std::uint64_t attempt;
    std::size_t root;
    Rational speed;
    numeric::RateInterval growth; // includes Ug
    bool operator==(const GrowthEndpoint&) const = default;
};
struct CriticalInterval {
    GrowthEndpoint lower, upper;
    bool operator==(const CriticalInterval&) const = default;
};
struct CriticalScan {
    FlutterTrial seed;
    std::vector<CriticalInterval> intervals;
    std::vector<std::vector<numeric::GrowthSign>> signs; // same order as input
    bool operator==(const CriticalScan&) const = default;
    bool interrupted{}; // unresolved physical eligibility or correspondence
};
// One increasing continuation chain of accepted points. Limits bound the
// input rational words (bits), total root observations (rows), and points.
// No coverage, first crossing or numerical acceptance follows from a bracket.
[[nodiscard]] numeric::Result<CriticalScan>
critical_intervals(std::span<const GrowthPoint>, FlutterQueueLimits,
                   const std::stop_token& = {}) noexcept;
// The caller reconstructs the accepted chain from verified spectra, including
// its MAC links, and validates pending trials separately with FlutterQueue.
// Check a saved prefix before consuming any new observations. This never runs
// the physical solver or uses a stored sign as an input to the decision.
[[nodiscard]] numeric::Result<CriticalScan>
resume_critical_intervals(std::span<const GrowthPoint> checked, std::span<const GrowthPoint> saved,
                          const CriticalScan& prefix, FlutterQueueLimits,
                          const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
