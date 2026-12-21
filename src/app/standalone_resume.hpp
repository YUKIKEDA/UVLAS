#pragma once

#include "resolved_case_document.hpp"
#include "validate_case.hpp"

#include <atomic>
#include <memory>
#include <uvlas/io/si_case.hpp>

namespace uvlas::app {

struct StandaloneResumeInput {
    ValidatedCase original;
    std::filesystem::path checkpoint;
    std::uint64_t number;
};

/// Capture the original Case and all its external references under its own root.
/// The checkpoint is a host path, not a path relative to this Case.
[[nodiscard]] std::expected<StandaloneResumeInput, CaseValidationFailure>
acquire_standalone_resume(const std::filesystem::path& checkpoint,
                          const std::filesystem::path& original,
                          const std::stop_token& = {}) noexcept;

[[nodiscard]] std::expected<io::SiCase, CaseValidationFailure>
convert_resume_case(const ValidatedCase&, const std::filesystem::path&, core::ResourcePlan&,
                    const std::stop_token&) noexcept;

/// Internal static boundary. The caller chooses a canonical committed directory;
/// public selection and continuation policies do not belong to this operation.
[[nodiscard]] std::expected<void, CaseValidationFailure> save_initial_flat_case(
    const std::filesystem::path& checkpoint, const std::filesystem::path& original,
    const std::filesystem::path& requirements, const std::stop_token& = {}) noexcept;

[[nodiscard]] std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
run_case(const std::filesystem::path& original, const std::filesystem::path& requirements,
         const std::stop_token& = {}, const std::atomic_flag* interrupt = nullptr) noexcept;

[[nodiscard]] std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
run_case(const ValidatedCase&, const std::filesystem::path& requirements,
         const std::stop_token& = {}) noexcept;

#if defined(_WIN32) || defined(__linux__)
class PreparedStaticCase;
using PreparedStaticCaseHandle = std::shared_ptr<const PreparedStaticCase>;
struct StaticCaseRecoveryHostLimits;

/// Keep a qualified reference in this process. Nothing is published during preparation.
[[nodiscard]] std::expected<PreparedStaticCaseHandle, CaseValidationFailure>
prepare_static_case(const std::filesystem::path& original,
                    const std::filesystem::path& requirements,
                    const std::stop_token& = {}) noexcept;

/// Reacquire and authenticate this invocation's inputs. Host limits can only reduce Case limits.
[[nodiscard]] std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
run_prepared_case(const PreparedStaticCaseHandle&, const std::filesystem::path& original,
                  const std::filesystem::path& requirements, const StaticCaseRecoveryHostLimits&,
                  const std::stop_token& = {}) noexcept;
#endif

[[nodiscard]] std::expected<void, CaseValidationFailure>
check_static_case(const std::filesystem::path& original, const std::filesystem::path& requirements,
                  const std::stop_token& = {}) noexcept;

/// Prepare from an immutable snapshot. No output path is opened or published.
[[nodiscard]] std::expected<void, CaseValidationFailure>
check_static_case(const ValidatedCase&, const std::filesystem::path& requirements,
                  const std::stop_token& = {}) noexcept;

int prepare_static(const std::filesystem::path& original, const std::filesystem::path& requirements,
                   const std::stop_token& stop, const std::atomic_flag& interrupt);

int run_static(const std::filesystem::path& original, const std::filesystem::path& requirements,
               const std::stop_token& stop, const std::atomic_flag* interrupt);

[[nodiscard]] std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
resume_case(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
            const std::filesystem::path& requirements, const std::stop_token& = {},
            const std::atomic_flag* interrupt = nullptr) noexcept;

int resume(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
           const std::filesystem::path& requirements, const std::stop_token& stop,
           const std::atomic_flag* interrupt);
} // namespace uvlas::app
