#pragma once
#include "io/si_value.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
struct FileRef {
    SourceId id;
    std::string_view path, role;
    SourceDigest digest;
    std::int64_t node;
};
struct CatalogLimits {
    TokenLimits token;
    std::uint64_t depth, work, entities, references, quantities, pointer_bytes, total_path_bytes;
};
struct CatalogIssue {
    std::int64_t node{};
    std::string_view family; // immutable descriptor in static storage
};
namespace static_detail {
class Preparation;
}
namespace schema_detail {
class Scan;
class ExternalAccess;
} // namespace schema_detail
/// Owns a structurally checked Case snapshot and its logical quantity table.
/// This is not a prepared model or a certificate of all physical constraints.
class FieldCatalog {
public:
    [[nodiscard]] std::span<const FileRef> files() const& noexcept {
        return files_;
    }
    std::span<const FileRef> files() const&& = delete;
    [[nodiscard]] std::optional<InputDocument::Identity> identity() const noexcept {
        return source_.identity();
    }
    FieldCatalog(FieldCatalog&&) noexcept = default;
    FieldCatalog& operator=(FieldCatalog&&) noexcept = default;
    [[nodiscard]] std::span<const SiTarget> quantities() const& noexcept {
        return targets_;
    }
    std::span<const SiTarget> quantities() const&& = delete;
    [[nodiscard]] numeric::Result<SiRows>
    match(const InputDocument& request, SiMapLimits request_limits, DocumentBudget& budget,
          std::stop_token cancel, std::optional<SiMapIssue>& diagnostic) const noexcept {
        return match_si_rows(source_, request, targets_, request_limits, budget, cancel,
                             diagnostic);
    }
    [[nodiscard]] numeric::Result<ConvertedQuantity>
    convert(const SiRows& request, NodeView node, QuantityLimits request_limits,
            std::stop_token cancel) const noexcept {
        return convert_quantity(source_, request, node, request_limits, cancel);
    }

private:
    friend class schema_detail::Scan;
    friend class static_detail::Preparation;
    friend class schema_detail::ExternalAccess;
    explicit FieldCatalog(InputDocument doc) : source_(std::move(doc)) {}
    InputDocument source_;
    std::unique_ptr<char[]> paths_;
    numeric::Array<SiTarget> targets_;
    numeric::Array<FileRef> files_;
};
[[nodiscard]] numeric::Result<FieldCatalog>
catalog_fields(const InputDocument& source, CatalogLimits limits, DocumentBudget& budget,
               std::stop_token cancel, std::optional<CatalogIssue>& issue) noexcept;
} // namespace uvlas::io
