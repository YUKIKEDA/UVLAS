#pragma once
#include "checkpoint_fingerprints.hpp"

#include <uvlas/io/si_case.hpp>
namespace uvlas::io::detail {

/// Frame the explicitly supplied, canonical SI requirements in the precision
/// group and the required budget codec in the version group.
[[nodiscard]] core::Result<CheckpointFingerprints> frame_resume_checkpoint_fingerprints(
    const SiCase&,
    std::span<const CheckpointFingerprintGroup, checkpoint_fingerprint_members.size()>,
    const SiLimits&, CheckpointFingerprintLimits, core::ResourcePlan&, core::Operation,
    const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
