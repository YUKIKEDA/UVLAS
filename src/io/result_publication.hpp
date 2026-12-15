#pragma once

#include "checkpoint_publication.hpp"
#include "reference_input.hpp"
#include "resolved_case_document.hpp"
#include "visualization_series.hpp"

#include <atomic>
#include <filesystem>

namespace uvlas::io::detail {

/// Reject a result parent inside the admitted checkpoint before solving.
[[nodiscard]] core::Result<void> verify_resume_output_parent(const std::filesystem::path&,
                                                             const ReadRoot& root,
                                                             const ReadRoot& checkpoint,
                                                             core::ResourcePlan&,
                                                             const std::stop_token&) noexcept;

/// Publish validated result documents and optional encoded observations under
/// one new name in an existing, caller-managed directory. Never replace it.
/// An optional lock-free interrupt flag is borrowed until the final rename.
/// If root is supplied, destination must be relative to that acquired directory.
[[nodiscard]] core::Result<void> publish_result_directory(
    const std::filesystem::path& destination, const ResolvedResultDocuments&, core::ResourcePlan&,
    const std::stop_token&, std::optional<std::string_view> observations_csv = {},
    const PublicationDeadline* deadline = nullptr, const ReadRoot* root = nullptr,
    const std::atomic_flag* interrupt = nullptr, const ReadRoot* checkpoint = nullptr,
    const VisualizationSeries* visualization = nullptr) noexcept;
} // namespace uvlas::io::detail
