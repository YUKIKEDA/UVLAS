#include "case_checkpoint_envelope.hpp"

#include "schema_identity.hpp"

namespace uvlas::app {

core::Result<io::detail::LoadedCheckpointDirectory>
read_case_checkpoint_envelope(const ValidatedCase& input, const io::SiCase& prepared,
                              io::SourceId manifest_source,
                              std::span<const io::detail::CheckpointFingerprintGroup,
                                        io::detail::checkpoint_fingerprint_members.size()>
                                  groups,
                              const CaseCheckpointEnvelopeLimits& limits, core::ResourcePlan& plan,
                              const std::stop_token& stop,
                              io::detail::CaseCheckpointDirectoryDiagnostic* diagnostic) noexcept {
    constexpr auto operation = core::Operation::Recover;
    using Code = core::FailureCode;
    if (diagnostic)
        *diagnostic = {};
    if (stop.stop_requested())
        return std::unexpected(core::Failure{Code::Cancelled, operation});
    const auto acquired = input.input.view();
    const auto owner = prepared.source_case();
    if (!acquired || !owner)
        return std::unexpected(core::Failure{Code::StaleGeneration, operation});
    const auto source = acquired->schema.identity();
    const auto counterpart = owner->get().identity();
    if (!source || !counterpart || !io::detail::same_identity(*source, input.identity) ||
        !io::detail::same_identity(*source, *counterpart))
        return std::unexpected(core::Failure{Code::StaleGeneration, operation});
    const auto root = acquired->schema.root();
    if (!root || !root->restart) {
        if (diagnostic)
            diagnostic->stage = io::detail::CaseCheckpointDirectoryStage::Restart;
        return std::unexpected(core::Failure{Code::InvalidInput, operation});
    }
    const auto capacity = root->resources.record().maximum_memory_bytes.unsigned_value();
    if (plan.byte_limit() > capacity) {
        core::FailureDetails details;
        details.resources.emplace(core::ResourceKind::Bytes, plan.byte_limit(), capacity);
        return std::unexpected(core::Failure{Code::ResourceExceeded, operation, details});
    }
    const auto expected = io::detail::frame_case_checkpoint_fingerprints(
        prepared, groups, limits.fingerprints, operation, stop);
    if (!expected)
        return std::unexpected(expected.error());
    return io::detail::read_case_checkpoint_directory(input.input, manifest_source, *expected,
                                                      limits.manifest, limits.directory, plan, stop,
                                                      diagnostic);
}

} // namespace uvlas::app
