#pragma once
#include "io/document.hpp"
#include "io/unit_recipe.hpp"

#include <stop_token>

namespace uvlas::io {
/// The schema supplies every logical quantity once. A rational has one target.
struct SiTarget {
    NodeView field;
    std::string_view pointer;
    Dimension dimension;
};
struct SiMapLimits {
    TokenLimits literal;
    std::uint64_t rows, pointer_bytes, text_bytes, work, scratch_bytes, owned_bytes,
        diagnostic_bytes;
};
enum class SiField {
    Document,
    ByteCount,
    Hash,
    Quantities,
    Target,
    Path,
    Exponents,
    Scale,
    Absolute,
    Relative
};
struct SiMapIssue {
    SiField field = SiField::Document;
    std::optional<std::int64_t> request_node;
    std::optional<std::size_t> target;
    bool path_omitted = false;
    std::unique_ptr<char[]> path;
    std::size_t length{};
};
struct SiRow {
    std::string_view pointer;
    Dimension dimension;
    SiLiteral scale, absolute, relative;
    std::int64_t field_ordinal;
};
namespace map_detail {
class Builder;
}
/// Immutable request values in target order. Borrowed rows expire with this owner.
/// Does not certify schema completeness or conversion error.
class SiRows {
public:
    SiRows(SiRows&&) noexcept = default;
    SiRows& operator=(SiRows&&) noexcept = default;
    [[nodiscard]] std::span<const SiRow> rows() const& noexcept {
        if (!rows_)
            return {};
        return {rows_.get(), count_};
    }
    std::span<const SiRow> rows() const&& = delete;
    [[nodiscard]] std::optional<InputDocument::Identity> source() const noexcept {
        if (!rows_)
            return {};
        return source_;
    }

private:
    friend class map_detail::Builder;
    explicit SiRows(InputDocument::Identity identity) : source_(identity) {}
    InputDocument::Identity source_;
    std::size_t count_{};
    std::unique_ptr<SiRow[]> rows_;
    std::unique_ptr<char[]> text_;
};

[[nodiscard]] numeric::Result<SiRows>
match_si_rows(const InputDocument& source, const InputDocument& requirements,
              std::span<const SiTarget> targets, SiMapLimits limits, DocumentBudget& budget,
              std::stop_token cancel, std::optional<SiMapIssue>& diagnostic) noexcept;
} // namespace uvlas::io
