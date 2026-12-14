#pragma once

#include "case_checkpoint_envelope.hpp"
#include "coupling/case_pg_chart.hpp"
#include "coupling/case_pg_flat_replay.hpp"
#include "io/checkpoint_runtime_images.hpp"
#include "recover_static_case.hpp"
#include "structure/pg_flat_reduction.hpp"

namespace uvlas::app {

struct FlatRhsRecoveryInput {
    const StaticCaseRecoveryLaunch& launch;
    const coupling::detail::CasePgChart& chart;
    const structure::detail::PgFlatReducedSystem& system;
    std::span<const io::detail::CheckpointFingerprintGroup,
              io::detail::checkpoint_fingerprint_members.size()>
        groups;
};

/// Recover the retained force projection for one fixed flat patch. This operation
/// does not authorize an equilibrium or the continuation of a time integrator.
[[nodiscard]] core::Result<numerics::PrecisionBuffer<double>>
recover_flat_rhs(const FlatRhsRecoveryInput&, io::SourceId, core::NumericalGeneration,
                 const CaseCheckpointEnvelopeLimits&, io::detail::CheckpointRuntimeImageLimits,
                 const std::stop_token&,
                 io::detail::CaseCheckpointDirectoryDiagnostic* = nullptr) noexcept;

struct StandaloneFlatInput {
    const StaticCaseRecoveryLaunch& launch;
    const coupling::detail::CasePgFlatReplayState& state;
};

struct PendingFlatRhs {
    io::detail::PendingCheckpoint snapshot;
    std::uint64_t execution_limit_ns;
};

[[nodiscard]] core::Result<PendingFlatRhs>
admit_standalone_flat_rhs(const StaticCaseRecoveryLaunch&, const std::filesystem::path&,
                          io::SourceId, const CaseCheckpointEnvelopeLimits&,
                          const std::stop_token&) noexcept;

struct StandaloneFlatRhs {
    numerics::PrecisionBuffer<double> projection;
    ResumeBudget budget;
    std::uint64_t checkpoint_number;
};

/// An authenticated first Newton RHS is already inside iteration one. Its
/// budget must agree with that physical phase before any correction is issued.
[[nodiscard]] core::Result<StandaloneFlatRhs>
recover_standalone_flat_rhs(const StandaloneFlatInput&, PendingFlatRhs&&, core::NumericalGeneration,
                            const CaseCheckpointEnvelopeLimits&,
                            io::detail::CheckpointRuntimeImageLimits,
                            const std::stop_token&) noexcept;

[[nodiscard]] core::Result<void> save_standalone_flat_rhs(
    const StandaloneFlatInput&, const ResumeBudget&, const std::filesystem::path&, std::uint64_t,
    const CaseCheckpointEnvelopeLimits&, io::detail::CheckpointRuntimeImageLimits,
    io::detail::CheckpointPublicationLimits, const std::stop_token&) noexcept;

/// Enter the first outer iteration once, then save the uncorrected physical system.
[[nodiscard]] core::Result<void> save_initial_flat_rhs(const StaticCaseRecoveryLaunch&,
                                                       coupling::detail::CasePgFlatReplay&,
                                                       const std::filesystem::path&, std::uint64_t,
                                                       const CaseCheckpointEnvelopeLimits&,
                                                       const std::stop_token&) noexcept;

struct ResumedFlatEquilibrium {
    coupling::detail::CasePgFlatEquilibriumAccepted accepted;
    ResumeBudget::Record consumed;
    std::uint64_t checkpoint_number;
};

[[nodiscard]] core::Result<ResumedFlatEquilibrium>
run_flat_equilibrium(const StaticCaseRecoveryLaunch&, coupling::detail::CasePgFlatReplay&,
                     const std::stop_token&) noexcept;

/// Keep the replay owner and launch live while using borrowed physical actions.
[[nodiscard]] core::Result<ResumedFlatEquilibrium>
resume_flat_equilibrium(const StaticCaseRecoveryLaunch&, PendingFlatRhs&&,
                        const CaseCheckpointEnvelopeLimits&, coupling::detail::CasePgFlatReplay&,
                        const std::stop_token&, bool* authenticated = nullptr) noexcept;

} // namespace uvlas::app
