#pragma once

#include "coupling/case_beam_chain_reference.hpp"
#include "coupling/case_pg_flat_equilibrium.hpp"
#include "coupling/case_pg_flat_replay.hpp"

namespace uvlas::app {

struct StaticReference {
    coupling::detail::CasePgFlatReplay flat;
    std::optional<coupling::detail::CaseBeamChainReference> beam;
};

[[nodiscard]] coupling::detail::CasePgFlatTrialLimits
flat_replay_trial_limits(const core::ResourcePlan&, const std::stop_token&) noexcept;

[[nodiscard]] coupling::detail::CasePgFlatEquilibriumLimits
flat_replay_equilibrium_limits(const core::ResourcePlan&, const std::stop_token&) noexcept;

[[nodiscard]] core::Result<core::PlannedBuffer<char>>
run_static_beam(const io::SiCase& source, const io::detail::ReferencedCase& references,
                core::ResourcePlan& plan, const std::stop_token& stop,
                const StaticReference*) noexcept;

[[nodiscard]] core::Result<void> check_static_reference(StaticReference&, const io::SiCase&,
                                                        const io::detail::ReferencedCase&,
                                                        core::Workspace&, core::ResourcePlan&,
                                                        const std::stop_token&) noexcept;

/// Rebuild a single qualified shell using the primary Case rule for the Gram
/// matrix. The caller owns the chart, the clock boundary and the shared ledger.
[[nodiscard]] core::Result<coupling::detail::CasePgFlatReplayState>
prepare_flat_replay(coupling::detail::CasePgFlatReplay&, const io::SiCase&,
                    core::NumericalGeneration, core::Workspace&, core::ResourcePlan&,
                    const std::stop_token&,
                    const coupling::detail::CasePgFlatReplayBoundary* = nullptr,
                    const io::detail::ReferencedCase* = nullptr) noexcept;
} // namespace uvlas::app
