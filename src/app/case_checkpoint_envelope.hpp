#pragma once

#include "checkpoint_directory.hpp"
#include "validate_case.hpp"

#include <uvlas/io/si_case.hpp>

namespace uvlas::app {

struct CaseCheckpointEnvelopeLimits {
    io::detail::CheckpointFingerprintLimits fingerprints;
    io::detail::CheckpointManifestLimits manifest;
    io::detail::CaseCheckpointDirectoryLimits directory;
};

/// The prepared codecs borrow the receiving execution for this call. Verify its source,
/// versioned input groups, manifest and all payloads before handing off the owned envelope.
/// Environment checks and physical-state reconstruction consume the result separately.
[[nodiscard]] core::Result<io::detail::LoadedCheckpointDirectory>
read_case_checkpoint_envelope(const ValidatedCase&, const io::SiCase&, io::SourceId manifest_source,
                              std::span<const io::detail::CheckpointFingerprintGroup,
                                        io::detail::checkpoint_fingerprint_members.size()>,
                              const CaseCheckpointEnvelopeLimits&, core::ResourcePlan&,
                              const std::stop_token&,
                              io::detail::CaseCheckpointDirectoryDiagnostic* = nullptr) noexcept;

} // namespace uvlas::app
