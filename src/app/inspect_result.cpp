#include "inspect_result.hpp"

#include "reference_input.hpp"
#include "result_documents.hpp"

#include <iostream>
#include <string_view>

#if defined(_WIN32)
#include <cstdio>
#include <fcntl.h>
#include <io.h>
#endif

namespace uvlas::app {
namespace {

using io::detail::FailedResultExit;

std::unexpected<ResultInspectionFailure> inspection_failure(core::Failure failure,
                                                            std::string_view subject) noexcept {
    return std::unexpected(ResultInspectionFailure{failure, subject});
}

int reject(core::FailureCode reason, std::string_view name) {
    std::cerr << "inspect: ";
    if (reason == core::FailureCode::Cancelled) {
        std::cerr << "inspection interrupted\n";
        return static_cast<int>(FailedResultExit::Interrupted);
    }
    if (reason == core::FailureCode::ResourceExceeded) {
        std::cerr << "resource limit exceeded at " << name << '\n';
        return static_cast<int>(FailedResultExit::Resources);
    }
    std::cerr << "could not verify " << name << '\n';
    return static_cast<int>(FailedResultExit::Persistence);
}

#if defined(_WIN32) || defined(__linux__)

using namespace io::detail;

constexpr std::uint64_t kib = 1024;
constexpr std::uint64_t mib = 1024 * kib;
constexpr std::uint64_t metadata_cap = mib;

[[nodiscard]] core::Result<ReferenceFileSnapshot>
read(const ReadRoot& root, std::string_view filename, ReferenceFileLimits limits,
     core::ResourcePlan& plan, const std::stop_token& stop,
     const io::SourceDigest* digest = nullptr) noexcept {
    const auto path = normalize_reference_path(filename, {filename.size(), filename.size(), 1},
                                               plan, stop, nullptr);
    if (!path) {
        return std::unexpected(path.error());
    }
    auto reader = root.open_file(*path, plan, stop, nullptr);
    if (!reader) {
        return std::unexpected(reader.error());
    }
    if (digest) {
        return read_reference_file(*reader, *digest, limits, plan, stop, nullptr);
    }
    return read_manifest_file(*reader, limits, plan, stop, nullptr);
}

#endif

} // namespace

std::expected<VerifiedResultFiles, ResultInspectionFailure>
read_verified_result_files(const std::filesystem::path& directory, core::ResourcePlan& plan,
                           const std::stop_token& stop) noexcept {
#if defined(_WIN32) || defined(__linux__)
    const auto root = ReadRoot::open(directory, stop);
    if (!root) {
        return inspection_failure(root.error(), "result directory");
    }
    constexpr ReferenceFileLimits metadata_file{metadata_cap, metadata_cap + 1, 4096, metadata_cap};
    auto status_file = read(*root, "status.json", metadata_file, plan, stop);
    if (!status_file) {
        return inspection_failure(status_file.error(), "status.json");
    }
    auto provenance_file = read(*root, "provenance.json", metadata_file, plan, stop);
    if (!provenance_file) {
        return inspection_failure(provenance_file.error(), "provenance.json");
    }
    const auto status = status_file->view();
    const auto provenance = provenance_file->view();
    if (!status || !provenance) {
        return inspection_failure({core::FailureCode::InvalidInput, core::Operation::WriteResults},
                                  "result metadata");
    }
    const io::InputLimits syntax{
        metadata_cap, 32,  8192,         8192,
        64 * kib,     128, metadata_cap, {io::ParserAllocationMode::EstimateAdmission, 32 * mib}};
    const auto checked =
        read_result_documents(status->bytes, provenance->bytes, syntax, plan, stop);
    if (!checked) {
        return inspection_failure(checked.error(), "status.json and provenance.json");
    }
    std::optional<ReferenceFileSnapshot> verified_case;
    if (const auto digest = checked->provenance().resolved_case) {
        auto resolved = read(
            *root, "resolved-case.json",
            {resolved_case_max_bytes, resolved_case_max_bytes + 1, 8192, resolved_case_max_bytes},
            plan, stop, &*digest);
        if (!resolved) {
            return inspection_failure(resolved.error(), "resolved-case.json");
        }
        verified_case.emplace(std::move(*resolved));
    }
    if (stop.stop_requested()) {
        return inspection_failure({core::FailureCode::Cancelled, core::Operation::WriteResults},
                                  "result metadata");
    }
    return VerifiedResultFiles{std::move(*status_file), std::move(*provenance_file),
                               checked->provenance(), std::move(verified_case)};
#else
    static_cast<void>(plan);
    static_cast<void>(directory);
    static_cast<void>(stop);
    return inspection_failure({core::FailureCode::Unsupported, core::Operation::WriteResults},
                              "this platform's result directory reader");
#endif
}

std::expected<io::detail::ReferenceFileSnapshot, ResultInspectionFailure>
inspect_result_file(const std::filesystem::path& directory, InspectionOutput output,
                    const std::stop_token& stop) noexcept {
    // Keep the existing allowance for paths and both metadata documents.
    constexpr auto inspection_overhead = 64ULL * 1024 * 1024;
    core::ResourcePlan plan{resolved_case_max_bytes + inspection_overhead};
    auto files = read_verified_result_files(directory, plan, stop);
    if (!files)
        return std::unexpected(files.error());
    if (output == InspectionOutput::ResolvedCase) {
        if (!files->resolved_case)
            return inspection_failure(
                {core::FailureCode::InvalidInput, core::Operation::WriteResults},
                "resolved-case.json");
        return std::move(*files->resolved_case);
    }
    if (output == InspectionOutput::Provenance)
        return std::move(files->provenance);
    return std::move(files->status);
}

int inspect_result(const std::filesystem::path& directory, InspectionOutput output,
                   const CliReadControl& control) {
    const auto result = inspect_result_file(directory, output, control.stop);
    if (control.interrupted())
        return reject(core::FailureCode::Cancelled, "result directory");
    if (!result) {
        return reject(result.error().failure.code, result.error().subject);
    }
    const auto document = result->view();
    if (!document) {
        return reject(core::FailureCode::InvalidInput, "result metadata");
    }
    const std::string_view text{reinterpret_cast<const char*>(document->bytes.data()),
                                document->bytes.size()};
#if defined(_WIN32)
    if (_setmode(_fileno(stdout), _O_BINARY) == -1) {
        return reject(core::FailureCode::InvalidInput, "result output");
    }
#endif
    std::cout << text << std::flush;
    return std::cout ? 0 : reject(core::FailureCode::InvalidInput, "result output");
}

} // namespace uvlas::app
