#pragma once
#include "io/external_json.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
enum class BulkType {
    Grid,
    Cord2R,
    Cord2C,
    Cord2S,
    Ctria3,
    Cquad4,
    Mat1,
    Mat8,
    Pshell,
    Pcomp,
    Cbeam,
    Pbeam,
    Conm2,
    Rbe2,
    Spc,
    Spc1,
    Spcadd
};
struct BulkField {
    std::string_view text;
    std::size_t line, column;
};
struct BulkCard {
    BulkType type;
    std::uint64_t id;
    BulkField name;
    std::span<const BulkField> data;
};
struct DeckLimit {
    std::uint64_t bytes, lines, cards, fields, expansions, work;
};
struct DeckIssue {
    SourceId source{};
    std::optional<std::size_t> line, column;
    std::optional<std::int64_t> node;
};
struct DeckBinding {
    std::size_t card;
    std::uint64_t target;
    std::int64_t row;
};
struct DeckSupport {
    std::uint64_t set, grid, target;
    unsigned mask;
    std::int64_t row;
};
struct DeckOrigin {
    InputDocument::Identity parent, sidecar;
    SourceId source;
    SourceDigest digest;
    std::int64_t declaration;
};
namespace deck_detail {
class Reader;
}
/// Authenticated Bulk Data with external references checked. Bindings are
/// selections, not certificates of physical material, frame or chart equivalence.
class DeckSelection {
public:
    DeckSelection(DeckSelection&&) noexcept = default;
    DeckSelection& operator=(DeckSelection&&) noexcept = default;
    [[nodiscard]] DeckOrigin origin() const noexcept {
        return origin_;
    }
    [[nodiscard]] std::span<const std::byte> bytes() const& noexcept {
        return raw_;
    }
    std::span<const std::byte> bytes() const&& = delete;
    [[nodiscard]] std::span<const BulkCard> cards() const& noexcept {
        return cards_;
    }
    std::span<const BulkCard> cards() const&& = delete;
    [[nodiscard]] std::span<const DeckBinding> bindings() const& noexcept {
        return bound_;
    }
    std::span<const DeckBinding> bindings() const&& = delete;
    [[nodiscard]] std::span<const DeckSupport> supports() const& noexcept {
        return supports_;
    }
    std::span<const DeckSupport> supports() const&& = delete;

private:
    friend class deck_detail::Reader;
    explicit DeckSelection(DeckOrigin origin) : origin_(origin) {}
    DeckOrigin origin_;
    numeric::Array<std::byte> raw_;
    numeric::Array<BulkField> fields_;
    numeric::Array<BulkCard> cards_;
    numeric::Array<DeckBinding> bound_;
    numeric::Array<DeckSupport> supports_;
};
[[nodiscard]] numeric::Result<DeckSelection> read_nastran(const FieldCatalog&, const RootSnapshots&,
                                                          SourceId, const CheckedJson&, DeckLimit,
                                                          DocumentBudget&, std::stop_token,
                                                          std::optional<DeckIssue>&) noexcept;
} // namespace uvlas::io
