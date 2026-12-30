#pragma once
#include "io/references.hpp"
#include "numeric/owned_array.hpp"
namespace uvlas::io {
struct ExternalLimits {
    InputLimits input;
    TokenLimits token;
    ExactLimits exact;
    std::uint64_t work;
};
struct ExternalIssue {
    SourceId file{};
    std::optional<std::int64_t> declaration, node;
    std::optional<InputDiagnostic> syntax;
};
struct ReferenceComponent {
    std::uint64_t observation;
    std::string_view name, unit;
    Rational value, uncertainty;
};
/// A closed JSON leaf only. Does not certify the mesh or computed observations.
class CheckedJson {
public:
    CheckedJson(CheckedJson&&) noexcept = default;
    CheckedJson& operator=(CheckedJson&&) noexcept = default;
    [[nodiscard]] std::span<const ReferenceComponent> components() const& noexcept {
        return components_;
    }
    std::span<const ReferenceComponent> components() const&& = delete;
    [[nodiscard]] const InputDocument& document() const& noexcept {
        return document_;
    }
    const InputDocument& document() const&& = delete;
    [[nodiscard]] InputDocument::Identity parent() const noexcept {
        return parent_;
    }
    [[nodiscard]] std::span<const FileRef> dependencies() const noexcept {
        return {};
    }

private:
    friend numeric::Result<CheckedJson>
    check_external_json(const FieldCatalog&, const RootSnapshots&, SourceId, ExternalLimits,
                        DocumentBudget&, std::stop_token, std::optional<ExternalIssue>&) noexcept;
    CheckedJson(InputDocument doc, InputDocument::Identity parent)
        : document_(std::move(doc)), parent_(parent) {}
    InputDocument document_;
    InputDocument::Identity parent_;
    numeric::Array<ReferenceComponent> components_;
};
[[nodiscard]] numeric::Result<CheckedJson>
check_external_json(const FieldCatalog&, const RootSnapshots&, SourceId, ExternalLimits,
                    DocumentBudget&, std::stop_token, std::optional<ExternalIssue>&) noexcept;
} // namespace uvlas::io
