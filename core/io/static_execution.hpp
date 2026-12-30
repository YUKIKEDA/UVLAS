#pragma once

#include "coupled/advance_j1.hpp"
#include "coupled/material_start.hpp"
#include "io/static_input.hpp"
#include "io/static_observations.hpp"
#include "io/static_policy.hpp"
#include "numeric/verified_comparison.hpp"

#include <variant>

namespace uvlas::io {
// All phase-specific capacities come from the caller. The validated case
// may further restrict them. An age interval is not a wake row capacity.
struct StaticRunLimits {
    coupled::j1::NewtonLimits solver;
    ObservationLimits observations;
    std::optional<std::uint64_t> host_nanoseconds;
    unsigned wake_intervals{1};
    // Optional local rank test for native flutter equilibria only.
    std::optional<numeric::ComparisonLimits> flutter_rank{};
};
struct StaticRun {
    Rational age_step;
    using Solution = std::variant<coupled::j1::Equilibrium, coupled::j1::FreeEquilibrium>;
    Solution equilibrium;
    [[nodiscard]] const coupled::j1::EquilibriumState& branch() const& {
        if (const auto* free = std::get_if<coupled::j1::FreeEquilibrium>(&equilibrium))
            return free->branch;
        return std::get<coupled::j1::Equilibrium>(equilibrium);
    }
    const coupled::j1::EquilibriumState& branch() const&& = delete;
    StaticObservations observations;
    numeric::ExecutionRecord execution;
};
// Fixed reference-seed run only. No new state escapes on lookup, solve,
// observation or deadline failure. All returned data outlive the input.
[[nodiscard]] numeric::Result<StaticRun>
run_static_plate(const StaticInput&, coupled::transfer::Key, const Rational& age_step,
                 const StaticRunLimits&, const std::stop_token& stop = {}) noexcept;
// The Case supplies h for both the age discretization and the Taylor
// auxiliary. This initial frame is not an accepted transient step.
struct PrescribedStart {
    StaticRun steady;
    coupled::j1::MaterialStart initial;
    numeric::ExecutionRecord execution;
};
[[nodiscard]] numeric::Result<PrescribedStart>
start_prescribed_plate(const PrescribedInput&, coupled::transfer::Key, const StaticRunLimits&,
                       const coupled::j1::InitialLimits&,
                       const std::stop_token& stop = {}) noexcept;
// Receives read-only views only at physical boundaries. Consumers copy the
// output they need before returning. No trial or Taylor state is emitted.
class PrescribedRecorder {
public:
    virtual ~PrescribedRecorder() = default;
    [[nodiscard]] virtual numeric::Result<void> begin(const coupled::j1::TransientModel&,
                                                      const PrescribedStart&) noexcept = 0;
    [[nodiscard]] virtual numeric::Result<void>
    accept(const coupled::j1::TransientModel&, const coupled::j1::AcceptedStep&,
           const numeric::ExecutionRecord&) noexcept = 0;
};
struct PrescribedCheckpoint;
// Internal integration result. The accepted endpoint retains the last two
// time levels and the entire material sheet. No output sampling is implied.
struct PrescribedRun {
    PrescribedStart start;
    coupled::j1::AcceptedStep last;
    numeric::ExecutionRecord execution;
};
[[nodiscard]] numeric::Result<PrescribedRun>
run_prescribed_plate(const PrescribedInput&, coupled::transfer::Key, const StaticRunLimits&,
                     const coupled::j1::InitialLimits&, const coupled::j1::AdvanceLimits&,
                     const std::stop_token& stop = {}, PrescribedRecorder* = nullptr,
                     const PrescribedCheckpoint* = nullptr) noexcept;
} // namespace uvlas::io
