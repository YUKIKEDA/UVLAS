#include "checkpoint_directory.hpp"
#include "checkpoint_directory_name.hpp"
#include "source_digest.hpp"

namespace uvlas::io::detail {
namespace {
constexpr auto recover = core::Operation::Recover;
constexpr auto corrupt = core::FailureCode::CheckpointCorrupt;
constexpr auto cancelled = core::FailureCode::Cancelled;
} // namespace

std::string_view CaseCheckpointDirectoryDiagnostic::pointer() const noexcept {
    if (!stage)
        return {};
    switch (*stage) {
    case CaseCheckpointDirectoryStage::Restart:
        return "/restart";
    case CaseCheckpointDirectoryStage::Compatibility:
        return "/restart/compatibility";
    case CaseCheckpointDirectoryStage::ManifestDigest:
        return "/restart/manifest_sha256";
    case CaseCheckpointDirectoryStage::Path:
    case CaseCheckpointDirectoryStage::Open:
    case CaseCheckpointDirectoryStage::Envelope:
        return "/restart/directory";
    }
    return {};
}

core::Result<CaseCheckpointLocation>
locate_case_checkpoint(const ReferenceInputView& acquired, ReferencePathLimits limits,
                       core::ResourcePlan& plan, const std::stop_token& stop,
                       CaseCheckpointDirectoryDiagnostic* diagnostic) noexcept {
    using Stage = CaseCheckpointDirectoryStage;
    const auto mark = [diagnostic](Stage stage) {
        if (diagnostic)
            diagnostic->stage = stage;
    };
    if (diagnostic)
        *diagnostic = {};
    auto result =
        core::guard_entry(recover, corrupt, {}, [&]() -> core::Result<CaseCheckpointLocation> {
            constexpr auto invalid = core::FailureCode::InvalidInput;
            if (stop.stop_requested())
                return std::unexpected(core::Failure{cancelled, recover});
            mark(Stage::Restart);
            const auto model = acquired.schema.root();
            if (!model || !model->restart)
                return std::unexpected(core::Failure{invalid, recover});
            const auto restart = model->restart->record();
            mark(Stage::ManifestDigest);
            const auto digest = decode_source_digest(restart.manifest_sha256.text());
            if (!digest)
                return std::unexpected(core::Failure{invalid, recover});
            mark(Stage::Path);
            if (!acquired.root)
                return std::unexpected(core::Failure{invalid, recover});
            auto path = normalize_reference_path(restart.directory.text(), limits, plan, stop,
                                                 diagnostic ? &diagnostic->path : nullptr);
            if (!path) {
                auto failure = path.error();
                failure.operation = recover;
                return std::unexpected(failure);
            }
            const auto normalized = path->text();
            const auto slash = normalized.rfind('/');
            const auto leaf = slash == normalized.npos ? normalized : normalized.substr(slash + 1);
            const auto number = parse_checkpoint_directory_name(leaf);
            if (!number) {
                if (diagnostic)
                    diagnostic->path.emplace(ReferencePathReason::InvalidPath, std::nullopt);
                return std::unexpected(core::Failure{invalid, recover});
            }
            return CaseCheckpointLocation{std::move(*path), *digest, *number};
        });
    if (diagnostic && (result || result.error().code == cancelled))
        *diagnostic = {};
    return result;
}

} // namespace uvlas::io::detail
