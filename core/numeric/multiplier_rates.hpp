#pragma once
#include "numeric/eigenpair.hpp"

#include <boost/multiprecision/cpp_int.hpp>

namespace uvlas::numeric {
struct RateInterval {
    boost::multiprecision::cpp_rational lower, upper;
    bool operator==(const RateInterval&) const = default;
};
struct PrincipalRates {
    RateInterval growth;            // log(|z|)/h in 1/s
    RateInterval angular_frequency; // arg(z)/h in rad/s, phase in (-pi,pi]
};
struct MultiplierRates {
    RootKind kind;
    bool at_static_boundary;
    std::optional<PrincipalRates> principal; // absent only at z=0
};
// Supply the physical multiplier (PairCheck::eigenvalue), never the scaled
// backend value. Bounds cover only evaluation of the given words, not
// errors in extraction or discretization. One step cannot select an alias.
[[nodiscard]] Result<MultiplierRates>
multiplier_rates(Multiplier, const boost::multiprecision::cpp_rational& step,
                 const std::stop_token& = {}) noexcept;
// Fine minus coarse growth in 1/s. Independent of alias selection.
// A zero multiplier has no finite logarithm.
[[nodiscard]] Result<RateInterval> half_step_growth(Multiplier coarse, Multiplier fine,
                                                    const boost::multiprecision::cpp_rational& step,
                                                    const std::stop_token& = {}) noexcept;
// Relative to the fine principal branch only. Neither mode correspondence
// nor the absence of still higher aliases follows from two multipliers.
struct StepPhase {
    int coarse_turns;
    RateInterval angular_difference; // fine minus lifted coarse, rad/s
    RateInterval coarse_hz, fine_hz; // unsigned cycle frequencies on these branches
};
[[nodiscard]] Result<StepPhase> compare_half_step(Multiplier coarse, Multiplier fine,
                                                  const boost::multiprecision::cpp_rational& step,
                                                  const std::stop_token& = {}) noexcept;
// Same sampling step, e.g. increasing wake duration at fixed h.
// The first mode is lifted to the nearest branch of the second.
[[nodiscard]] Result<RateInterval> same_step_growth(Multiplier first, Multiplier second,
                                                    const boost::multiprecision::cpp_rational& step,
                                                    const std::stop_token& = {}) noexcept;
[[nodiscard]] Result<StepPhase> compare_same_step(Multiplier first, Multiplier second,
                                                  const boost::multiprecision::cpp_rational& step,
                                                  const std::stop_token& = {}) noexcept;
// Nearest lifts on the two speed edges and the two step or duration comparisons.
// A zero mismatch is necessary for these lifts to agree, never sufficient
// to select an absolute frequency or identify a physical mode.
struct PhaseLoop {
    int coarse_speed, fine_speed;
    int parent_refinement, child_refinement;
    int mismatch;
};
struct StepMultipliers {
    Multiplier coarse, fine;
};
[[nodiscard]] Result<PhaseLoop> compare_phase_loop(StepMultipliers parent, StepMultipliers child,
                                                   const std::stop_token& = {}) noexcept;
[[nodiscard]] Result<PhaseLoop> compare_duration_loop(StepMultipliers parent, StepMultipliers child,
                                                      const std::stop_token& = {}) noexcept;
// Only the restored physical multiplier may be used with the Case step.
struct CheckedRates {
    PairCheck pair;
    MultiplierRates rates;
};
[[nodiscard]] Result<CheckedRates> with_rates(Result<PairCheck>&&,
                                              const boost::multiprecision::cpp_rational& step,
                                              const std::stop_token& = {}) noexcept;
} // namespace uvlas::numeric
