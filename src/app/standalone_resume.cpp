#include "standalone_resume.hpp"

#include "checkpoint_directory_name.hpp"
#include "si_case_file.hpp"
#include "si_host_limits.hpp"

#include <algorithm>
#include <iostream>

namespace uvlas::app {
namespace {
constexpr auto operation = core::Operation::Recover;
using core::FailureCode;

std::unexpected<CaseValidationFailure> reject(FailureCode code, std::string_view stage) noexcept {
    return std::unexpected(CaseValidationFailure{{code, operation}, stage, {}, {}});
}
} // namespace

std::expected<StandaloneResumeInput, CaseValidationFailure>
acquire_standalone_resume(const std::filesystem::path& checkpoint,
                          const std::filesystem::path& original,
                          const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return reject(FailureCode::Cancelled, "cancelled");
    try {
        const auto valid_path = [](const std::filesystem::path& path) {
            return !path.empty() && path.native().find(std::filesystem::path::value_type{}) ==
                                        std::filesystem::path::string_type::npos;
        };
        if (!valid_path(original) || !valid_path(checkpoint))
            return reject(FailureCode::InvalidInput, "expected two nonempty paths");
        const auto leaf = checkpoint.filename().u8string();
        if (!io::detail::parse_checkpoint_directory_name(
                {reinterpret_cast<const char*>(leaf.data()), leaf.size()}))
            return reject(FailureCode::InvalidInput, "expected checkpoint-<number>");
        auto input = validate_case_file(original, stop);
        if (!input) {
            input.error().failure.operation = operation;
            return std::unexpected(std::move(input.error()));
        }
        const auto view = input->input.view();
        if (!view)
            return reject(FailureCode::StaleGeneration, "Case identity");
        const auto root = view->schema.root();
        if (!root)
            return reject(FailureCode::StaleGeneration, "Case schema");
        if (root->restart)
            return reject(FailureCode::InvalidInput, "original Case must not declare /restart");
        return StandaloneResumeInput{std::move(*input), checkpoint};
    } catch (const std::bad_alloc&) {
        return reject(FailureCode::ResourceExceeded, "Case acquisition");
    } catch (...) {
        return reject(FailureCode::InvalidInput, "Case acquisition");
    }
}

std::expected<io::SiCase, CaseValidationFailure>
convert_resume_case(const ValidatedCase& original, const std::filesystem::path& requirements,
                    core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    io::detail::SiDocumentDiagnostic document;
    io::SiDiagnostic numeric;
    auto converted =
        convert_case_with_requirements(original, requirements, memory, stop, document, numeric);
    if (!converted) {
        try {
            auto failure = converted.error();
            failure.operation = operation;
            std::string location;
            if (document.row)
                location = "/quantities/" + std::to_string(*document.row);
            if (!document.field.empty())
                location += "/" + std::string{document.field};
            if (document.pointer.size() != 0)
                location += " Case " +
                            std::string{document.pointer.values().data(), document.pointer.size()};
            else if (const auto path = numeric.path())
                location += " Case " + std::string{*path};
            return std::unexpected(CaseValidationFailure{failure, "SI requirements",
                                                         std::move(location), document.byte});
        } catch (...) {
            return reject(FailureCode::ResourceExceeded, "SI diagnostics");
        }
    }
    return std::move(*converted);
}

std::expected<void, CaseValidationFailure> resume_case(const std::filesystem::path& checkpoint,
                                                       const std::filesystem::path& original,
                                                       const std::filesystem::path& requirements,
                                                       const std::stop_token& stop) noexcept {
    auto input = acquire_standalone_resume(checkpoint, original, stop);
    if (!input)
        return std::unexpected(std::move(input.error()));
    const auto source = input->original.input.view();
    if (!source)
        return reject(FailureCode::StaleGeneration, "Case source");
    const auto root = source->schema.root();
    if (!root)
        return reject(FailureCode::StaleGeneration, "Case root");
    core::ResourcePlan memory{
        std::min(si_host_bytes, root->resources.record().maximum_memory_bytes.unsigned_value())};
    const auto converted = convert_resume_case(input->original, requirements, memory, stop);
    if (!converted)
        return std::unexpected(converted.error());
    // Do not claim success for conversion alone: a complete physical codec is mandatory.
    return reject(FailureCode::Unsupported, "unsupported physical checkpoint codec");
}

std::string resume_diagnostic(const CaseValidationFailure& error) {
    std::string message{error.stage};
    if (!error.location.empty())
        message += " at " + error.location;
    if (error.byte)
        message += " (byte " + std::to_string(*error.byte) + ")";
    return message;
}

int resume(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
           const std::filesystem::path& requirements) {
    const auto result = resume_case(checkpoint, original, requirements);
    if (result)
        return 0;
    const auto& error = result.error();
    std::cerr << "resume: " << resume_diagnostic(error) << '\n';
    switch (error.failure.code) {
    case FailureCode::PrecisionUnresolved:
        return 4;
    case FailureCode::Cancelled:
        return 130;
    case FailureCode::ResourceExceeded:
        return 5;
    case FailureCode::CheckpointIncompatible:
    case FailureCode::CheckpointCorrupt:
        return 6;
    default:
        return 2;
    }
}
} // namespace uvlas::app
