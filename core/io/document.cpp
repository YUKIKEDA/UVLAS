#include "io/document.hpp"

#include "io/document_plan.hpp"
#include "numeric/exact_storage.hpp"
#include "numeric/owned_array.hpp"

#include <boost/hash2/sha2.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <charconv>
#include <functional>
#include <limits>
#include <new>
#include <string>
#include <utility>

#if !defined(UVLAS_NLOHMANN_JSON_ALLOCATION_REPAIR) || UVLAS_NLOHMANN_JSON_ALLOCATION_REPAIR != 1
#error "Strict SAX requires the allocation-safe nlohmann-json overlay"
#endif

namespace uvlas::io {
namespace document_detail {
using numeric::Code;
using numeric::Failure;
using numeric::Result;
using Json = nlohmann::json;
using Size = std::size_t;
constexpr Size none = std::numeric_limits<Size>::max();
struct Node {
    Value value;
    Size head = none, count = 0;
};
struct Edge {
    Size next = none, member = none;
};
struct Member {
    std::string_view key;
    Size parent, event;
};
struct Frame {
    Size parent, last = none, pending = none;
};
struct Storage {
    InputDocument::Identity identity{};
    Size node_count{}, member_count{}, text_count{};
    Size max_depth{}, max_string{}, max_decimal{};
    std::unique_ptr<std::byte[]> source;
    std::unique_ptr<Node[]> nodes;
    std::unique_ptr<Edge[]> edges;
    std::unique_ptr<Member[]> members;
    std::unique_ptr<char[]> text;
};

class Reader {
    InputLimits limits_;
    InputDiagnostic& diagnostic_;
    std::unique_ptr<Storage> tree_;
    std::unique_ptr<Frame[]> stack_;
    std::unique_ptr<Size[]> slots_;
    Size slot_count_ = 0, depth_ = 0, nodes_ = 0, members_ = 0, used_ = 0;
    std::uint64_t event_ = 0;
    Code code_ = Code::InvalidInput;
    bool stop(Reason reason, Code code = Code::InvalidInput) noexcept {
        diagnostic_.reason = reason;
        code_ = code;
        return false;
    }
    bool exhausted(Quota kind, std::uint64_t cap) noexcept {
        diagnostic_.quota = kind;
        diagnostic_.limit = cap;
        return stop(Reason::Limit, Code::ResourceExceeded);
    }
    bool append(Value value) noexcept {
        diagnostic_.event = event_++;
        if (nodes_ >= limits_.nodes || nodes_ >= tree_->identity.bytes)
            return exhausted(Quota::Nodes, limits_.nodes);
        const auto index = nodes_++;
        tree_->nodes[index].value = value;
        if (depth_) {
            auto& frame = stack_[depth_ - 1];
            auto& parent = tree_->nodes[frame.parent];
            if (frame.last == none)
                parent.head = index;
            else
                tree_->edges[frame.last].next = index;
            ++parent.count;
            tree_->edges[index].member = frame.pending;
            frame.pending = none;
            frame.last = index;
        }
        return true;
    }
    bool start(Value tag) noexcept {
        if (!append(tag))
            return false;
        if (depth_ >= limits_.depth || depth_ >= tree_->identity.bytes)
            return exhausted(Quota::Depth, limits_.depth);
        stack_[depth_++] = Frame{nodes_ - 1};
        tree_->max_depth = std::max(depth_, tree_->max_depth);
        return true;
    }
    bool end() noexcept {
        diagnostic_.event = event_++;
        --depth_;
        return true;
    }
    bool copy_text(std::string_view value, std::string_view& result, bool number = false) noexcept {
        auto& peak = number ? tree_->max_decimal : tree_->max_string;
        peak = std::max(peak, value.size());
        const auto cap = number ? limits_.decimal_bytes : limits_.string_bytes;
        if (value.size() > cap)
            return exhausted(number ? Quota::Decimal : Quota::String, cap);
        if (value.size() > std::min<Size>(limits_.text_bytes, tree_->identity.bytes) - used_)
            return exhausted(Quota::Text, limits_.text_bytes);
        if (value.empty()) {
            result = {};
            return true;
        }
        auto* start_ptr = tree_->text.get() + used_;
        std::copy(value.begin(), value.end(), start_ptr);
        result = std::string_view{start_ptr, value.size()};
        used_ += value.size();
        return true;
    }

public:
    Reader(InputLimits limits, InputDiagnostic& diag) : limits_(limits), diagnostic_(diag) {}
    bool null() noexcept {
        return append(std::monostate{});
    }
    bool boolean(bool b) noexcept {
        return append(b);
    }
    bool number_integer(Json::number_integer_t n) noexcept {
        return append(n);
    }
    bool number_unsigned(Json::number_unsigned_t n) noexcept {
        return append(n);
    }
    bool number_float(Json::number_float_t, const Json::string_t& token) noexcept {
        diagnostic_.event = event_;
        std::string_view spelling;
        return copy_text(token, spelling, true) && append(DecimalToken{spelling});
    }
    bool string(Json::string_t& text) noexcept {
        diagnostic_.event = event_;
        std::string_view view;
        return copy_text(text, view) && append(view);
    }
    bool binary(Json::binary_t&) noexcept {
        return stop(Reason::Syntax);
    }
    bool start_array(Size) noexcept {
        return start(ArrayTag{});
    }
    bool start_object(Size) noexcept {
        return start(ObjectTag{});
    }
    bool end_array() noexcept {
        return end();
    }
    bool end_object() noexcept {
        return end();
    }
    bool key(Json::string_t& text) noexcept {
        diagnostic_.event = event_++;
        auto& frame = stack_[depth_ - 1];
        if (text.size() > limits_.string_bytes)
            return exhausted(Quota::String, limits_.string_bytes);
        Size slot = (std::hash<std::string_view>{}(text) ^ frame.parent) % slot_count_;
        while (slots_[slot]) {
            const auto& member = tree_->members[slots_[slot] - 1];
            if (member.parent == frame.parent && member.key == text)
                return stop(Reason::Duplicate);
            slot = (slot + 1) % slot_count_;
        }
        if (members_ >= limits_.members || members_ >= tree_->identity.bytes)
            return exhausted(Quota::Members, limits_.members);
        std::string_view name;
        if (!copy_text(text, name))
            return false;
        frame.pending = members_;
        tree_->members[members_] = {name, frame.parent, *diagnostic_.event};
        slots_[slot] = ++members_;
        return true;
    }
    bool parse_error(Size position, const Json::string_t&, const Json::exception& error) noexcept {
        diagnostic_.event = event_++;
        const std::string_view message{error.what()};
        if (message == "Unknown exception")
            return stop(Reason::Allocation, Code::ResourceExceeded);
        if (position != 0 && position - 1 <= tree_->identity.bytes)
            diagnostic_.byte = position - 1;
        if (error.id == 406)
            return stop(Reason::NumberRange, Code::Nonfinite);
        const auto reason = message.substr(0, message.find("; last read: '"));
        if (reason.contains("ill-formed UTF-8"))
            return stop(Reason::Utf8);
        if (reason.contains("surrogate") ||
            reason.contains("forbidden character after backslash") ||
            reason.contains("4 hex digits"))
            return stop(Reason::Escape);
        return stop(Reason::Syntax);
    }

private:
    template <Size N>
    bool envelope(const std::array<std::string_view, N>& names, Size required,
                  std::string_view schema) noexcept {
        const auto& root = tree_->nodes[0];
        if (!std::holds_alternative<ObjectTag>(root.value)) {
            diagnostic_.event = 0;
            return stop(Reason::RootType);
        }
        std::array<bool, N> seen{};
        const Member* unknown = nullptr;
        for (auto child = root.head; child != none; child = tree_->edges[child].next) {
            const auto& member = tree_->members[tree_->edges[child].member];
            const auto it = std::ranges::find(names, member.key);
            if (it == names.end()) {
                if (!unknown || member.key < unknown->key)
                    unknown = &member;
                continue;
            }
            seen[static_cast<Size>(it - names.begin())] = true;
            if (it == names.begin()) {
                diagnostic_.event = member.event + 1;
                const auto* text = std::get_if<std::string_view>(&tree_->nodes[child].value);
                if (!text)
                    return stop(Reason::SchemaType);
                if (*text != schema)
                    return stop(Reason::UnsupportedSchema, Code::Unsupported);
            }
        }
        if (unknown) {
            diagnostic_.event = unknown->event;
            return stop(Reason::UnknownKey);
        }
        for (Size field = 0; field < required; ++field) {
            if (!seen[field]) {
                diagnostic_.event.reset();
                diagnostic_.missing_field = field;
                return stop(Reason::MissingKey);
            }
        }
        return true;
    }
    bool parse(Envelope type) {
        const std::span<const std::byte> raw(tree_->source.get(), tree_->identity.bytes);
        const auto zero = std::ranges::find(raw, std::byte{});
        if (zero != raw.end()) {
            diagnostic_.byte = static_cast<Size>(zero - raw.begin());
            return stop(Reason::RawZero);
        }
        if (raw.size() >= 3 && raw[0] == std::byte{0xef} && raw[1] == std::byte{0xbb} &&
            raw[2] == std::byte{0xbf}) {
            diagnostic_.byte = 0;
            return stop(Reason::Bom);
        }
        const auto* data = reinterpret_cast<const char*>(raw.data());
        // Only UTF-8 JSON is admitted by the qualified text parser.
        auto input = nlohmann::detail::input_adapter(data, data + raw.size());
        nlohmann::detail::parser<Json, decltype(input)> parser(std::move(input), nullptr, true,
                                                               false);
        if (!parser.sax_parse(this, true))
            return false;
        static constexpr std::array<std::string_view, 12> fields{
            "schema",   "units",     "model",  "flow",    "analysis", "observations",
            "numerics", "resources", "output", "initial", "restart",  "provenance"};
        static constexpr std::array<std::string_view, 4> si{"schema", "source_byte_count",
                                                            "source_sha256", "quantities"};
        static constexpr std::array<std::string_view, 3> observation{"schema", "condition_sha256",
                                                                     "observations"};
        static constexpr std::array<std::string_view, 7> gmsh{
            "schema", "geometry", "length", "shells", "supports", "joints", "conversion"};
        static constexpr std::array<std::string_view, 11> nastran{
            "schema", "geometry", "generator", "units",  "shells",    "materials",
            "beams",  "masses",   "supports",  "joints", "conversion"};
        if (type == Envelope::Checkpoint) {
            static constexpr std::array<std::string_view, 4> manifest{"schema", "byte_order",
                                                                      "fingerprints", "chunks"};
            return envelope(manifest, manifest.size(), "uvlas.checkpoint/1");
        }
        if (type == Envelope::ObservationReference)
            return envelope(observation, observation.size(), "uvlas.observation-reference/1");
        if (type == Envelope::GmshSidecar)
            return envelope(gmsh, gmsh.size() - 1, "uvlas.gmsh-sidecar/1");
        if (type == Envelope::NastranSidecar)
            return envelope(nastran, nastran.size() - 1, "uvlas.nastran-sidecar/1");
        return type == Envelope::Case ? envelope(fields, 9, "uvlas.case/1")
                                      : envelope(si, 4, "uvlas.si-requirements/1");
    }

    bool allocate(Size n, DocumentBudget& budget) {
        const Size m = std::min<Size>(limits_.members, n);
        const Size nodes = std::min<Size>(limits_.nodes, n);
        const Size text = std::min<Size>(limits_.text_bytes, n);
        const Size depth = std::min<Size>(limits_.depth, n);
        if (m > (none - 1) / 2)
            return exhausted(Quota::Storage, budget.capacity);
        slot_count_ = 2 * m + 1;
        auto remaining = budget.capacity;
        const auto reserve = [&](Size count, Size width) {
            if (count > remaining / width)
                return false;
            remaining -= count * width;
            return true;
        };
        if (!reserve(budget.charged, 1) || !reserve(1, sizeof(Storage)) || !reserve(n, 1) ||
            !reserve(nodes, sizeof(Node)) || !reserve(nodes, sizeof(Edge)) ||
            !reserve(m, sizeof(Member)) || !reserve(text, 1) || !reserve(depth, sizeof(Frame)) ||
            !reserve(slot_count_, sizeof(Size)))
            return exhausted(Quota::Storage, budget.capacity);
        tree_ = std::make_unique<Storage>();
        budget.charged += sizeof(Storage);
        auto make = [&]<class T>(std::unique_ptr<T[]>& target, Size count) {
            if (count) {
                target = numeric::owned_array<T>(count);
                budget.charged += count * sizeof(T);
            }
        };
        make(tree_->source, n);
        make(tree_->nodes, nodes);
        make(tree_->edges, nodes);
        make(tree_->members, m);
        make(tree_->text, text);
        make(stack_, depth);
        make(slots_, slot_count_);
        return true;
    }

public:
    Result<InputDocument> read(std::span<const std::byte> bytes, Envelope type,
                               DocumentBudget& budget) {
        const auto n = bytes.size();
        const auto reject = [&] { return std::unexpected(Failure{code_, "input.read"}); };
        if (n > limits_.source) {
            exhausted(Quota::Source, limits_.source);
            return reject();
        }
        const std::array quotas{limits_.source,    limits_.depth,        limits_.nodes,
                                limits_.members,   limits_.string_bytes, limits_.decimal_bytes,
                                limits_.text_bytes};
        constexpr std::array names{Quota::Source, Quota::Depth,   Quota::Nodes, Quota::Members,
                                   Quota::String, Quota::Decimal, Quota::Text};
        for (Size i = 0; i < quotas.size(); ++i) {
            if (!std::in_range<std::int64_t>(quotas[i]) || !std::in_range<std::size_t>(quotas[i])) {
                exhausted(names[i], quotas[i]);
                return reject();
            }
        }
        if ((type != Envelope::Case && type != Envelope::SiRequirements &&
             type != Envelope::ObservationReference && type != Envelope::GmshSidecar &&
             type != Envelope::NastranSidecar && type != Envelope::Checkpoint) ||
            (limits_.mode != Admission::EstimateAdmission &&
             limits_.mode != Admission::RequireProvenBound)) {
            stop(Reason::InvalidPolicy);
            return reject();
        }
        if (limits_.mode == Admission::RequireProvenBound) {
            stop(Reason::Unproven, Code::Unsupported);
            return reject();
        }
        auto plan = forecast(n, std::min<Size>(n, limits_.depth), diagnostic_);
        if (!plan)
            return std::unexpected(plan.error());
        diagnostic_.plan = *plan;
        if (plan->forecast > limits_.parser_bytes || !numeric::LimbBudget::admit(plan->forecast)) {
            exhausted(Quota::Parser, limits_.parser_bytes);
            return reject();
        }
        if (!allocate(n, budget))
            return reject();
        boost::hash2::sha2_256 hash;
        if (n) {
            std::copy(bytes.begin(), bytes.end(), tree_->source.get());
            hash.update(tree_->source.get(), n);
        }
        const auto bytes_hash = hash.result();
        SourceDigest digest{};
        std::copy(bytes_hash.begin(), bytes_hash.end(), digest.begin());
        diagnostic_.digest = digest;
        tree_->identity = {diagnostic_.source, digest, type, *plan, n};
        if (!n) {
            diagnostic_.byte = 0;
            stop(Reason::Syntax);
            return reject();
        }
        if (!parse(type))
            return reject();
        tree_->node_count = nodes_;
        tree_->member_count = members_;
        tree_->text_count = used_;
        return InputDocument{std::move(tree_)};
    }
};
} // namespace document_detail

using document_detail::Storage;
bool InputDocument::within_quotas(const InputLimits& q) const noexcept {
    return storage_ && storage_->identity.bytes <= q.source && storage_->max_depth <= q.depth &&
           storage_->node_count <= q.nodes && storage_->member_count <= q.members &&
           storage_->max_string <= q.string_bytes && storage_->max_decimal <= q.decimal_bytes &&
           storage_->text_count <= q.text_bytes;
}
numeric::Result<InputDocument> InputDocument::clone(DocumentBudget& budget) const noexcept try {
    if (!storage_)
        return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "input.clone"});
    const auto& src = *storage_;
    if (budget.charged > budget.capacity || sizeof(Storage) > budget.capacity - budget.charged)
        throw std::bad_alloc{};
    auto copy = std::make_unique<Storage>();
    budget.charged += sizeof(Storage);
    copy->identity = src.identity;
    copy->node_count = src.node_count;
    copy->member_count = src.member_count;
    copy->text_count = src.text_count;
    copy->max_depth = src.max_depth;
    copy->max_string = src.max_string;
    copy->max_decimal = src.max_decimal;
    const auto duplicate = [&]<class T>(const std::unique_ptr<T[]>& values, std::size_t size) {
        if (!size)
            return std::unique_ptr<T[]>{};
        if (size > (budget.capacity - budget.charged) / sizeof(T))
            throw std::bad_alloc{};
        auto out = numeric::owned_array<T>(size);
        budget.charged += size * sizeof(T);
        std::copy_n(values.get(), size, out.get());
        return out;
    };
    copy->source = duplicate(src.source, src.identity.bytes);
    copy->nodes = duplicate(src.nodes, src.node_count);
    copy->edges = duplicate(src.edges, src.node_count);
    copy->members = duplicate(src.members, src.member_count);
    copy->text = duplicate(src.text, src.text_count);
    auto rebind = [&](std::string_view& text) {
        if (text.empty())
            text = {};
        else
            text = {copy->text.get() + (text.data() - src.text.get()), text.size()};
    };
    for (std::size_t i = 0; i < src.node_count; ++i) {
        auto& value = copy->nodes[i].value;
        if (auto* text = std::get_if<std::string_view>(&value))
            rebind(*text);
        if (auto* decimal = std::get_if<DecimalToken>(&value))
            rebind(decimal->spelling);
    }
    for (std::size_t i = 0; i < src.member_count; ++i)
        rebind(copy->members[i].key);
    return InputDocument(std::move(copy));
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "input.clone"});
}
InputDocument::~InputDocument() = default;
InputDocument::InputDocument(std::unique_ptr<Storage> storage) noexcept
    : storage_(std::move(storage)) {}
InputDocument::InputDocument(InputDocument&&) noexcept = default;
InputDocument& InputDocument::operator=(InputDocument&&) noexcept = default;
std::optional<InputDocument::Identity> InputDocument::identity() const noexcept {
    if (!storage_)
        return {};
    return storage_->identity;
}
std::optional<NodeView> InputDocument::root() const& noexcept {
    if (!storage_)
        return {};
    return NodeView{storage_.get(), 0};
}
std::span<const std::byte> InputDocument::snapshot() const& noexcept {
    if (!storage_)
        return {};
    return {storage_->source.get(), storage_->identity.bytes};
}
std::int64_t NodeView::ordinal() const noexcept {
    return static_cast<std::int64_t>(index_);
}
Value NodeView::value() const noexcept {
    return owner_->nodes[index_].value;
}
std::size_t NodeView::size() const noexcept {
    return owner_->nodes[index_].count;
}
std::optional<NodeView> NodeView::first() const noexcept {
    const auto child = owner_->nodes[index_].head;
    if (child == document_detail::none)
        return {};
    return NodeView{owner_, child};
}
std::optional<NodeView> NodeView::next() const noexcept {
    const auto sibling = owner_->edges[index_].next;
    if (sibling == document_detail::none)
        return {};
    return NodeView{owner_, sibling};
}
std::optional<std::string_view> NodeView::key() const noexcept {
    const auto member = owner_->edges[index_].member;
    if (member == document_detail::none)
        return {};
    return owner_->members[member].key;
}
std::optional<NodeView> NodeView::find(std::string_view name) const noexcept {
    for (auto child = first(); child; child = child->next())
        if (child->key() == name)
            return child;
    return {};
}
numeric::Result<InputDocument> read_document(std::span<const std::byte> bytes, SourceId source,
                                             Envelope type, InputLimits limits,
                                             DocumentBudget& budget,
                                             std::optional<InputDiagnostic>& diagnostic) noexcept {
    diagnostic.reset();
    InputDiagnostic info{};
    info.source = source;
    try {
        auto result = document_detail::Reader{limits, info}.read(bytes, type, budget);
        if (!result)
            diagnostic = info;
        return result;
    } catch (const std::bad_alloc&) {
        info.reason = Reason::Allocation;
        diagnostic = info;
        return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "input.allocate"});
    } catch (...) {
        info.reason = Reason::UnexpectedException;
        diagnostic = info;
        return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "input.read"});
    }
}
numeric::Result<std::uint64_t> read_id(NodeView node) noexcept {
    const auto value = node.value();
    if (const auto* text = std::get_if<std::string_view>(&value); text && !text->empty()) {
        std::uint64_t id{};
        const auto end = text->data() + text->size();
        const auto result = std::from_chars(text->data(), end, id);
        if (result.ec == std::errc{} && result.ptr == end)
            return id;
    }
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "input.id"});
}
numeric::Result<std::int64_t> read_index(NodeView node) noexcept {
    const auto value = node.value();
    if (const auto* i = std::get_if<std::int64_t>(&value); i && *i >= 0)
        return *i;
    if (const auto* i = std::get_if<std::uint64_t>(&value); i && *i <= INT64_MAX)
        return static_cast<std::int64_t>(*i);
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "input.index"});
}
} // namespace uvlas::io
