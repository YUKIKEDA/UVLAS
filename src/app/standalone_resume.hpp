#pragma once

#include "validate_case.hpp"

namespace uvlas::app {

struct StandaloneResumeInput {
    ValidatedCase original;
    std::filesystem::path checkpoint;
};

/// Capture the original Case and all its external references under its own root.
/// The checkpoint is a host path, not a path relative to this Case.
[[nodiscard]] std::expected<StandaloneResumeInput, CaseValidationFailure>
acquire_standalone_resume(const std::filesystem::path& checkpoint,
                          const std::filesystem::path& original,
                          const std::stop_token& = {}) noexcept;

[[nodiscard]] std::expected<void, CaseValidationFailure>
resume_case(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
            const std::filesystem::path& requirements, const std::stop_token& = {}) noexcept;

int resume(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
           const std::filesystem::path& requirements);
} // namespace uvlas::app
