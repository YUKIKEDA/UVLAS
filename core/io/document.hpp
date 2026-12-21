#pragma once
#include "numeric/failure.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <string_view>
#include <variant>

namespace uvlas::io {
struct SourceId {
    std::uint64_t value;
};
using SourceDigest = std::array<unsigned char, 32>;
enum class Envelope {
    Case,
    SiRequirements,
    ObservationReference,
    GmshSidecar,
    NastranSidecar,
    Checkpoint
};
enum class Admission { EstimateAdmission, RequireProvenBound };
/// Zero is a hard limit. Parser admission and owned allocations use separate caps.
struct InputLimits {
    std::uint64_t source, depth, nodes, members, string_bytes, decimal_bytes, text_bytes;
    Admission mode;
    std::uint64_t parser_bytes;
};
/// Successful allocations remain charged even after a later parse failure.
struct DocumentBudget {
    std::uint64_t capacity;
    std::uint64_t charged{};
};
enum class Quota { Source, Depth, Nodes, Members, String, Decimal, Text, Parser, Storage };
enum class Reason {
    InvalidPolicy,
    UnknownLibrary,
    Unproven,
    Limit,
    Allocation,
    UnexpectedException,
    Bom,
    RawZero,
    Syntax,
    Utf8,
    Escape,
    NumberRange,
    Duplicate,
    RootType,
    SchemaType,
    UnsupportedSchema,
    UnknownKey,
    MissingKey
};
struct ParserPlan {
    enum class Library { Msvc, Gnu };
    Library library;
    unsigned revision, iterator_debug;
    std::uint64_t forecast;
    static constexpr unsigned model = 1;
    static constexpr std::string_view parser = "3.12.0#3";
    // Static literals, valid independently of the caller's arrays.
    std::array<std::string_view, 10> source_hashes;
};
struct InputDiagnostic {
    SourceId source{};
    Reason reason{};
    std::optional<SourceDigest> digest;
    std::optional<std::uint64_t> byte, event;
    std::optional<Quota> quota;
    std::optional<std::uint64_t> limit;
    std::optional<ParserPlan> plan;
    std::optional<std::size_t> missing_field;
};
namespace document_detail {
struct Storage;
class Reader;
} // namespace document_detail
struct DecimalToken {
    std::string_view spelling;
};
struct ArrayTag {};
struct ObjectTag {};
using Value = std::variant<std::monostate, bool, std::string_view, std::int64_t, std::uint64_t,
                           DecimalToken, ArrayTag, ObjectTag>;

/// Borrows the immutable document. Do not retain across owner move or destruction.
class NodeView {
public:
    bool operator==(const NodeView&) const noexcept = default;
    [[nodiscard]] std::int64_t ordinal() const noexcept;
    [[nodiscard]] Value value() const noexcept;
    [[nodiscard]] std::size_t size() const noexcept;
    [[nodiscard]] std::optional<NodeView> first() const noexcept;
    [[nodiscard]] std::optional<NodeView> next() const noexcept;
    [[nodiscard]] std::optional<std::string_view> key() const noexcept;
    [[nodiscard]] std::optional<NodeView> find(std::string_view name) const noexcept;

private:
    friend class InputDocument;
    NodeView(const document_detail::Storage* owner, std::size_t index) noexcept
        : owner_(owner), index_(index) {}
    const document_detail::Storage* owner_;
    std::size_t index_;
};

/// Strict JSON and a known root envelope only. No nested schema or SI qualification.
class InputDocument {
public:
    // Recheck the seven SAX quotas after reading the resource declaration.
    [[nodiscard]] bool within_quotas(const InputLimits&) const noexcept;
    [[nodiscard]] bool owns(NodeView node) const noexcept {
        return storage_ && node.owner_ == storage_.get();
    }
    [[nodiscard]] numeric::Result<InputDocument> clone(DocumentBudget&) const noexcept;
    ~InputDocument();
    InputDocument(InputDocument&&) noexcept;
    InputDocument& operator=(InputDocument&&) noexcept;
    [[nodiscard]] std::optional<NodeView> root() const& noexcept;
    std::optional<NodeView> root() const&& = delete;
    [[nodiscard]] std::span<const std::byte> snapshot() const& noexcept;
    std::span<const std::byte> snapshot() const&& = delete;
    struct Identity {
        SourceId source;
        SourceDigest digest;
        Envelope envelope;
        ParserPlan parser;
        std::size_t bytes;
    };
    [[nodiscard]] std::optional<Identity> identity() const noexcept;

private:
    friend class document_detail::Reader;
    explicit InputDocument(std::unique_ptr<document_detail::Storage>) noexcept;
    std::unique_ptr<document_detail::Storage> storage_;
};

[[nodiscard]] numeric::Result<InputDocument>
read_document(std::span<const std::byte> bytes, SourceId source, Envelope envelope,
              InputLimits limits, DocumentBudget& budget,
              std::optional<InputDiagnostic>& diagnostic) noexcept;
[[nodiscard]] numeric::Result<std::uint64_t> read_id(NodeView node) noexcept;
[[nodiscard]] numeric::Result<std::int64_t> read_index(NodeView node) noexcept;
} // namespace uvlas::io
