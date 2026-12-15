#pragma once

#include "cli_read_control.hpp"
#include "reference_file_snapshot.hpp"
#include "result_documents.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>
#include <stop_token>
#include <string_view>

namespace uvlas::app {

/// A resolved Case published by the static host must fit the inspection reader.
/// The caller's allocation plan can impose a lower limit.
inline constexpr std::uint64_t resolved_case_max_bytes = 256ULL * 1024 * 1024;

struct ResultInspectionFailure {
    core::Failure failure;
    std::string_view subject;
};

struct VerifiedResultFiles {
    io::detail::ReferenceFileSnapshot status;
    io::detail::ReferenceFileSnapshot provenance;
    io::detail::ResultProvenance identities;
    std::optional<io::detail::ReferenceFileSnapshot> resolved_case;
};

/// Read the metadata and any declared resolved Case from one open directory.
/// The identities describe only the bytes authenticated by this call.
[[nodiscard]] std::expected<VerifiedResultFiles, ResultInspectionFailure>
read_verified_result_files(const std::filesystem::path&, core::ResourcePlan&,
                           const std::stop_token&) noexcept;

enum class InspectionOutput : std::uint8_t { Status, Provenance, ResolvedCase };

/// Return the selected original bytes of a result whose metadata and optional resolved case agree.
[[nodiscard]] std::expected<io::detail::ReferenceFileSnapshot, ResultInspectionFailure>
inspect_result_file(const std::filesystem::path&, InspectionOutput,
                    const std::stop_token& = {}) noexcept;

int inspect_result(const std::filesystem::path&, InspectionOutput, const CliReadControl&);

} // namespace uvlas::app
