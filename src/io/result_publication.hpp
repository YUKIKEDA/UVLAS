#pragma once

#include "resolved_case_document.hpp"

#include <filesystem>

namespace uvlas::io::detail {

/// Publish validated result documents and optional encoded observations under
/// one new name in an existing, caller-managed directory. Never replace it.
[[nodiscard]] core::Result<void>
publish_result_directory(const std::filesystem::path& destination, const ResolvedResultDocuments&,
                         core::ResourcePlan&, const std::stop_token&,
                         std::optional<std::string_view> observations_csv = {}) noexcept;
} // namespace uvlas::io::detail
