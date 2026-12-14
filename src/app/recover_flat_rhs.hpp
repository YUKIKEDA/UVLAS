#pragma once

#include "case_checkpoint_envelope.hpp"
#include "coupling/case_pg_chart.hpp"
#include "io/checkpoint_runtime_images.hpp"
#include "structure/pg_flat_reduction.hpp"

namespace uvlas::app {

struct FlatRhsRecoveryInput {
    const ValidatedCase& validated;
    const io::SiCase& prepared;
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
                 core::ResourcePlan&, const std::stop_token&,
                 io::detail::CaseCheckpointDirectoryDiagnostic* = nullptr) noexcept;

} // namespace uvlas::app
