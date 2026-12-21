#pragma once

#include "checkpoint_publication.hpp"
#include "inspect_result.hpp"
#include "resolved_case_document.hpp"
#include "resume_budget.hpp"
#include "standalone_resume.hpp"
#include "validate_case.hpp"

#include <chrono>
#include <memory>
#include <uvlas/io/si_case.hpp>
#include <uvlas/structure/pg_prepared_patch.hpp>

namespace uvlas::app {

/// Start once after Case acquisition; bind the Case limit after SI conversion.
class StaticCaseRecoveryClock {
public:
    explicit StaticCaseRecoveryClock(const ValidatedCase&, std::optional<std::uint64_t> host_cap,
                                     std::stop_token) noexcept;

    [[nodiscard]] core::Result<void> bind(const io::SiCase&, const structure::PgReferenceLimits&,
                                          core::ResourcePlan&) noexcept;
    [[nodiscard]] std::uint64_t elapsed_ns() const noexcept;
    [[nodiscard]] core::Result<ResumeLimits> resume_limits() const noexcept;
    /// During SI conversion only the host cap is known. Later checks use both caps.
    [[nodiscard]] core::Result<void>
    admit(std::optional<std::uint64_t> host_cap = {}) const noexcept;
    /// The deadline borrows this clock during synchronous directory publication.
    [[nodiscard]] io::detail::PublicationDeadline
    publication_deadline(std::uint64_t limit_ns) const& noexcept {
        return {this, limit_ns, [](const void* clock, std::uint64_t limit) noexcept {
                    return static_cast<const StaticCaseRecoveryClock*>(clock)->admit(limit);
                }};
    }
    [[nodiscard]] io::detail::PublicationDeadline
    publication_deadline(std::uint64_t) const&& = delete;
    [[nodiscard]] bool ready_for(const io::SchemaIdentity&, const std::stop_token&) const noexcept;

private:
    std::chrono::steady_clock::time_point started_;
    io::SchemaIdentity identity_;
    std::stop_token stop_;
    std::optional<std::uint64_t> initial_host_cap_;
    std::optional<std::uint64_t> bound_cap_{};
    std::optional<ResumeLimits> case_limits_{};
};

/// A native preparation policy supplies one explicit SI requirement per catalog quantity.
using StaticCaseSiRequirements = core::Result<io::SiRequest> (*)(const ValidatedCase&,
                                                                 const io::SiCatalog&,
                                                                 const io::SiLimits&,
                                                                 core::ResourcePlan&,
                                                                 io::SiDiagnostic*) noexcept;

struct StaticCaseRecoveryInput {
    io::SiCase source;
    StaticCaseRecoveryClock clock;
};

/// Admit the acquired fixed structural Case before SI work and carry its clock into recovery.
/// The same Case and plan must be used for subsequent preparation and recovery.
[[nodiscard]] core::Result<StaticCaseRecoveryInput>
prepare_static_case_recovery_input(const ValidatedCase&, StaticCaseSiRequirements,
                                   const io::SiLimits&, const structure::PgReferenceLimits&,
                                   std::optional<std::uint64_t> host_wall_nanoseconds,
                                   core::ResourcePlan&, io::SiDiagnostic* = nullptr) noexcept;

struct VerifiedSavedStaticCase {
    StaticCaseRecoveryInput prepared;
    io::detail::ResolvedCaseDocument document;
};

/// Reproduce the saved run's input ledger using its original acquired Case and
/// explicit host requirements. This checks exact source provenance, not physical
/// compatibility with a different Case declaring a restart.
[[nodiscard]] std::expected<VerifiedSavedStaticCase, ResultInspectionFailure>
prepare_saved_static_case(const ValidatedCase&, const std::filesystem::path& result_directory,
                          StaticCaseSiRequirements, const io::SiLimits&,
                          const structure::PgReferenceLimits&,
                          io::detail::ResolvedCaseDocumentLimits,
                          std::optional<std::uint64_t> host_wall_nanoseconds, core::ResourcePlan&,
                          io::SiDiagnostic* = nullptr) noexcept;

struct StaticCaseRecoveryHostLimits {
    std::optional<std::uint64_t> maximum_memory_bytes;
    std::optional<std::uint64_t> maximum_wall_nanoseconds;
};

struct StaticCasePreparation {
    StaticCaseRecoveryInput prepared;
    std::unique_ptr<core::ResourcePlan> memory;
};

/// Convert the already acquired Case. The caller keeps the validated input and
/// its external references alive throughout the synchronous preparation.
[[nodiscard]] std::expected<StaticCasePreparation, CaseValidationFailure>
prepare_static_input(const ValidatedCase&, const std::filesystem::path& requirements,
                     StaticCaseRecoveryHostLimits, const structure::PgReferenceLimits&) noexcept;

/// A synchronous solve borrows the original snapshot and a per-call preparation.
struct StaticCaseView {
    const ValidatedCase& validated;
    const StaticCaseRecoveryInput& prepared;
    core::ResourcePlan* memory;
};

struct StaticCaseRecoveryLaunch {
    ValidatedCase validated;
    StaticCaseRecoveryInput prepared;
    std::unique_ptr<core::ResourcePlan> memory;

    [[nodiscard]] StaticCaseView view() const& noexcept {
        return {validated, prepared, memory.get()};
    }
    [[nodiscard]] StaticCaseView view() const&& = delete;
};

/// Compare all acquired files and all declarations, including repeated and nested edges.
/// Source bytes have already been authenticated. Absolute acquisition roots may differ.
[[nodiscard]] core::Result<void> match_prepared_references(const io::detail::ReferencedCase&,
                                                           const io::detail::ReferencedCase&,
                                                           const StaticCaseRecoveryClock&) noexcept;

/// Immutable owners for one static preparation. A successful input match does
/// not qualify a chart, execution environment, or resources for another solve.
class PreparedStaticInputs {
public:
    /// Transfer ownership only on success.
    [[nodiscard]] static core::Result<PreparedStaticInputs> retain(StaticCaseRecoveryLaunch&&,
                                                                   const io::SiLimits&) noexcept;
    /// Check the new call using only its own allocation plan and clock.
    [[nodiscard]] core::Result<void> match(StaticCaseView, const io::SiLimits&) const noexcept;
    [[nodiscard]] const io::SiCase& source() const& noexcept {
        return stored_.prepared.source;
    }
    [[nodiscard]] const io::SiCase& source() const&& = delete;
    [[nodiscard]] const ValidatedCase& validated() const& noexcept {
        return stored_.validated;
    }
    [[nodiscard]] const ValidatedCase& validated() const&& = delete;

private:
    friend class PreparedStaticCase;
    PreparedStaticInputs(StaticCaseRecoveryLaunch&& run, io::SourceDigest precision) noexcept
        : stored_(std::move(run)), precision_(precision) {}
    StaticCaseRecoveryLaunch stored_;
    io::SourceDigest precision_;
};

[[nodiscard]] std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure>
prepare_validated_static_case(ValidatedCase&&, const std::filesystem::path& requirements,
                              StaticCaseRecoveryHostLimits,
                              const structure::PgReferenceLimits&) noexcept;

struct StandaloneStaticLaunch {
    StaticCaseRecoveryLaunch launch;
    std::filesystem::path checkpoint;
    std::uint64_t number;
};

[[nodiscard]] std::expected<StandaloneStaticLaunch, CaseValidationFailure>
prepare_standalone_static_case(const std::filesystem::path& checkpoint,
                               const std::filesystem::path& original,
                               const std::filesystem::path& requirements,
                               StaticCaseRecoveryHostLimits,
                               const structure::PgReferenceLimits&) noexcept;

/// Take ownership of the validated Case and its open root without reopening any input.
/// Keep the same plan for the subsequent geometry and recovery phases.
[[nodiscard]] std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure>
prepare_static_case_recovery_launch(std::expected<ValidatedCase, CaseValidationFailure>&&,
                                    StaticCaseRecoveryHostLimits, StaticCaseSiRequirements,
                                    const io::SiLimits&, const structure::PgReferenceLimits&,
                                    io::SiDiagnostic* = nullptr) noexcept;

struct SavedStaticCaseRequest {
    const ValidatedCase& original;
    const std::filesystem::path& directory;
    StaticCaseSiRequirements requirements;
    io::detail::ResolvedCaseDocumentLimits limits;
};

/// For an exact replay, verify the explicitly supplied original run and match all
/// model source records and SI quantities to the receiving Case. The restart
/// declaration is not part of the original document. Physical fingerprints and
/// execution conditions must still be checked by the checkpoint reader.
[[nodiscard]] std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure>
prepare_verified_static_case_replay(std::expected<ValidatedCase, CaseValidationFailure>&&,
                                    const SavedStaticCaseRequest&, StaticCaseRecoveryHostLimits,
                                    StaticCaseSiRequirements, const io::SiLimits&,
                                    const structure::PgReferenceLimits&,
                                    io::SiDiagnostic* = nullptr) noexcept;

/// Round the Case SI duration down to nanoseconds before applying the host cap.
[[nodiscard]] core::Result<std::uint64_t>
case_wall_nanoseconds(const io::SiCase&, const structure::PgReferenceLimits&,
                      std::optional<std::uint64_t> host_cap, core::ResourcePlan&) noexcept;

} // namespace uvlas::app
