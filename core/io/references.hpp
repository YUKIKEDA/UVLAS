#pragma once
#include "io/schema.hpp"
#include "numeric/owned_array.hpp"

#include <filesystem>
#include <string>

namespace uvlas::io {
struct FileLimits {
    std::uint64_t bytes, requested, reads, hashed;
};
struct SnapshotLimits {
    std::uint64_t declarations, sources, path_bytes, depth, work;
    FileLimits file, total;
};
struct AcquisitionLimits {
    InputLimits input;
    CatalogLimits catalog;
    FileLimits manifest;
};
struct SiFileLimits {
    InputLimits input;
    FileLimits file;
    SiMapLimits match;
    std::uint64_t path_bytes;
};
struct MatchedRequirements {
    InputDocument document;
    SiRows rows;
};
enum class ReferenceReason {
    Origin,
    Path,
    RootEscape,
    Open,
    Link,
    NotRegular,
    Cycle,
    Duplicate,
    Read,
    Modified,
    Digest,
    Limit,
    Stop,
    Format,
    Unsupported
};
struct ReferenceIssue {
    ReferenceReason reason{};
    std::optional<std::int64_t> node;
    std::optional<std::uint64_t> size;
};
namespace reference_detail {
class Collector;
class RestartAccess;
struct Origin;
} // namespace reference_detail
enum class CaseUse { Prepare, Run, Resume };
/// Owns one catalog and its pinned acquisition origin. No default working directory for memory.
class ReferenceInput {
public:
    ReferenceInput(ReferenceInput&&) noexcept;
    ReferenceInput& operator=(ReferenceInput&&) noexcept;
    ~ReferenceInput();
    [[nodiscard]] static numeric::Result<ReferenceInput>
    file(const std::filesystem::path& manifest, SourceId, AcquisitionLimits, DocumentBudget&,
         std::stop_token, std::optional<ReferenceIssue>&) noexcept;
    [[nodiscard]] static numeric::Result<ReferenceInput>
    memory(std::span<const std::byte>, SourceId,
           const std::optional<std::filesystem::path>& reference_root, AcquisitionLimits,
           DocumentBudget&, std::stop_token, std::optional<ReferenceIssue>&) noexcept;
    [[nodiscard]] const FieldCatalog& catalog() const& noexcept {
        return catalog_;
    }
    const FieldCatalog& catalog() const&& = delete;
    // Independent host path, not a FileRef resolved under the Case root.
    [[nodiscard]] numeric::Result<MatchedRequirements>
    match_requirements(const std::filesystem::path&, SourceId, SiFileLimits, DocumentBudget&,
                       std::optional<SiMapIssue>&, const std::stop_token& stop = {}) const noexcept;
    [[nodiscard]] numeric::Result<void> check_origin(CaseUse) const noexcept;

private:
    friend class reference_detail::Collector;
    friend class static_detail::Preparation;
    friend class reference_detail::RestartAccess;
    ReferenceInput(FieldCatalog, std::unique_ptr<reference_detail::Origin>) noexcept;
    FieldCatalog catalog_;
    std::unique_ptr<reference_detail::Origin> origin_;
};
struct Declaration {
    std::int64_t node;
    std::size_t source;
};
struct RootFile {
    SourceId id;
    std::string declared, path;
    std::string_view role; // static FD literal
    SourceDigest digest;
    numeric::Array<std::byte> bytes;
};
/// Only direct declarations. File-format parsing and descendant discovery remain separate.
class RootSnapshots {
public:
    RootSnapshots(RootSnapshots&&) noexcept = default;
    RootSnapshots& operator=(RootSnapshots&&) noexcept = default;
    [[nodiscard]] std::span<const Declaration> declarations() const& noexcept {
        return edges_;
    }
    std::span<const Declaration> declarations() const&& = delete;
    [[nodiscard]] std::span<const RootFile> sources() const& noexcept {
        return files_;
    }
    std::span<const RootFile> sources() const&& = delete;
    [[nodiscard]] numeric::Result<std::span<const std::byte>>
    lookup(const FieldCatalog&, SourceId, std::string_view role) const& noexcept;
    numeric::Result<std::span<const std::byte>> lookup(const FieldCatalog&, SourceId,
                                                       std::string_view) const&& = delete;

private:
    friend class reference_detail::Collector;
    explicit RootSnapshots(InputDocument::Identity identity) : identity_(identity) {}
    InputDocument::Identity identity_;
    numeric::Array<Declaration> edges_;
    numeric::Array<RootFile> files_;
};
[[nodiscard]] numeric::Result<RootSnapshots>
acquire_root_references(const ReferenceInput&, SnapshotLimits, DocumentBudget&, std::stop_token,
                        std::optional<ReferenceIssue>&) noexcept;

/// Keeps the checked Case and its direct files together. Each format reader
/// still validates its own content against the retained snapshots.
class LoadedCase {
public:
    LoadedCase(LoadedCase&&) noexcept = default;
    LoadedCase& operator=(LoadedCase&&) noexcept = default;

    /// Moves the parent only on success, so acquisition failures are retryable.
    [[nodiscard]] static numeric::Result<LoadedCase>
    capture(ReferenceInput&&, SnapshotLimits, DocumentBudget&, std::stop_token,
            std::optional<ReferenceIssue>&) noexcept;
    [[nodiscard]] const ReferenceInput& input() const& noexcept {
        return input_;
    }
    const ReferenceInput& input() const&& = delete;
    /// Null for a Case with no direct file declaration.
    [[nodiscard]] const RootSnapshots* references() const& noexcept {
        return files_ ? &*files_ : nullptr;
    }
    const RootSnapshots* references() const&& = delete;

private:
    LoadedCase(ReferenceInput&&, std::optional<RootSnapshots>&&) noexcept;
    ReferenceInput input_;
    std::optional<RootSnapshots> files_;
};
} // namespace uvlas::io
