#pragma once

#include "resolved_case_document.hpp"

#include <filesystem>

namespace uvlas::io::detail {

/// Optional final admission using the caller's clock after all staged files are checked.
struct ResultPublicationDeadline {
    const void* clock;
    std::uint64_t limit_ns;
    core::Result<void> (*check)(const void*, std::uint64_t) noexcept;
};

/// Publish validated result documents and optional encoded observations under
/// one new name in an existing, caller-managed directory. Never replace it.
[[nodiscard]] core::Result<void>
publish_result_directory(const std::filesystem::path& destination, const ResolvedResultDocuments&,
                         core::ResourcePlan&, const std::stop_token&,
                         std::optional<std::string_view> observations_csv = {},
                         const ResultPublicationDeadline* deadline = nullptr) noexcept;
} // namespace uvlas::io::detail
