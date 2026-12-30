#include "io/external_detail.hpp"
#include "io/nastran_detail.hpp"
#include "numeric/owned_array.hpp"

#include <charconv>
namespace uvlas::io::deck_detail {
namespace {
Text trim(Text v) {
    auto first = v.find_first_not_of(' ');
    if (first == Text::npos)
        return {};
    return v.substr(first, v.find_last_not_of(' ') - first + 1);
}
Type kind(Text name) {
    constexpr Text names[] = {"GRID",  "CORD2R", "CORD2C", "CORD2S", "CTRIA3", "CQUAD4",
                              "MAT1",  "MAT8",   "PSHELL", "PCOMP",  "CBEAM",  "PBEAM",
                              "CONM2", "RBE2",   "SPC",    "SPC1",   "SPCADD"};
    auto it = std::find(std::begin(names), std::end(names), name);
    supported(it != std::end(names));
    return static_cast<Type>(it - std::begin(names));
}
struct Line {
    Text raw, head, tail;
    Size line, next = SIZE_MAX;
    bool free, large, continuation, used = false;
};
} // namespace
U number(Text v) {
    valid(v.size() <= 8);
    if (v.starts_with('+'))
        v.remove_prefix(1);
    valid(!v.empty());
    U value = 0;
    auto [end, ec] = std::from_chars(v.data(), v.data() + v.size(), value);
    valid(ec == std::errc{} && end == v.data() + v.size() && value < 100000000);
    return value;
}
void Reader::parse() {
    Text bytes(reinterpret_cast<const char*>(out_.raw_.data()), out_.raw_.size());
    numeric::Array<Line> lines;
    numeric::Array<std::pair<Text, Size>> named;
    Size n = 0;
    while (!bytes.empty()) {
        step();
        admit(++n <= cap_.lines);
        locate({{}, n, 1});
        auto end = bytes.find('\n');
        auto raw = bytes.substr(0, end);
        bytes.remove_prefix(end == Text::npos ? bytes.size() : end + 1);
        if (raw.ends_with('\r'))
            raw.remove_suffix(1);
        raw = raw.substr(0, raw.find('$'));
        if (trim(raw).empty())
            continue;
        supported(raw.size() <= 80);
        for (char c : raw)
            valid(c >= 32 && c <= 126);
        auto comma = raw.find(',');
        bool free = comma < 9;
        auto head = trim(raw.substr(0, free ? comma : 8));
        bool more = head.empty() || head.starts_with('+') || head.starts_with('*');
        bool large = head.starts_with('*') || head.ends_with('*');
        supported(!free || !large);
        auto tail = free || raw.size() <= 72 ? Text{} : trim(raw.substr(72));
        if (more && head.size() > 1) {
            supported(!free);
            grow(named, cap_.lines);
            named.emplace_back(head.substr(1), lines.size());
        }
        grow(lines, cap_.lines);
        lines.push_back({raw, head, tail, n, SIZE_MAX, free, large, more});
    }
    valid(!lines.empty());
    std::sort(named.begin(), named.end(), [&](auto a, auto b) {
        step();
        return a < b;
    });
    for (Size i = 1; i < named.size(); ++i) {
        locate({{}, lines[named[i].second].line, 1});
        valid(named[i].first != named[i - 1].first);
    }
    for (Size i = 0; i < lines.size(); ++i) {
        auto& line = lines[i];
        locate({{}, line.line, 73});
        if (line.tail.size() > 1) {
            line.next = find(named, line.tail.substr(1), [](auto v) { return v.first; })->second;
        } else if (i + 1 < lines.size() && lines[i + 1].continuation &&
                   lines[i + 1].head.size() <= 1) {
            line.next = i + 1;
        } else
            valid(line.tail.empty());
    }
    // Physical continuations can precede their owner. Walk only from headers;
    // each continuation must be consumed exactly once.
    for (Size i = 0; i < lines.size(); ++i) {
        auto& start = lines[i];
        if (start.continuation)
            continue;
        locate({{}, start.line, 1});
        auto type = kind(start.large ? start.head.substr(0, start.head.size() - 1) : start.head);
        Size begin = out_.fields_.size();
        for (Size j = i; j != SIZE_MAX; j = lines[j].next) {
            step();
            auto& line = lines[j];
            locate({{}, line.line, 1});
            valid(!line.used);
            supported(line.free == start.free && line.large == start.large);
            line.used = true;
            auto push = [&](Size column, Text v) {
                grow(out_.fields_, cap_.fields);
                auto token = trim(v);
                if (!token.empty())
                    column += v.find_first_not_of(' ');
                out_.fields_.push_back({token, line.line, column});
            };
            auto raw = line.raw;
            if (line.free) {
                Size pos = raw.find(',') + 1;
                while (true) {
                    auto comma = raw.find(',', pos);
                    push(pos + 1, raw.substr(pos, comma - pos));
                    if (comma == Text::npos)
                        break;
                    pos = comma + 1;
                }
                if (line.next != SIZE_MAX)
                    supported((out_.fields_.size() - begin) % 8 == 0);
            } else {
                Size width = line.large ? 16 : 8;
                for (Size pos = 8; pos < 72; pos += width)
                    push(pos + 1, pos >= raw.size() ? Text{} : raw.substr(pos, width));
            }
        }
        Size count = out_.fields_.size() - begin;
        valid(!start.large || count % 8 == 0);
        auto first = out_.fields_[begin];
        locate(first);
        U id = number(first.text);
        valid(id > 0);
        // Store offsets until growth has finished, then install stable spans.
        grow(out_.cards_, cap_.cards);
        out_.cards_.push_back({type, id, {start.head, start.line, 1}, {}});
        grow(ids_, cap_.cards);
        ids_.push_back({{domain(type), id}, begin});
    }
    for (auto& line : lines) {
        locate({{}, line.line, 1});
        valid(line.used);
    }
    for (Size i = 0; i < ids_.size(); ++i) {
        auto end = i + 1 < ids_.size() ? ids_[i + 1].row : out_.fields_.size();
        out_.cards_[i].data = std::span(out_.fields_).subspan(ids_[i].row, end - ids_[i].row);
        ids_[i].row = i;
    }
}
DeckSelection Reader::run(std::span<const std::byte> bytes, NodeView root, NodeView table) {
    valid(!bytes.empty());
    admit(bytes.size() <= cap_.bytes);
    step(bytes.size());
    room(out_.raw_, bytes.size());
    out_.raw_.assign(bytes.begin(), bytes.end());
    parse();
    verify();
    bind(root, table);
    step(0);
    return std::move(out_);
}
} // namespace uvlas::io::deck_detail
namespace uvlas::io {
numeric::Result<DeckSelection> read_nastran(const FieldCatalog& parent, const RootSnapshots& files,
                                            SourceId source, const CheckedJson& side,
                                            DeckLimit limits, DocumentBudget& budget,
                                            std::stop_token stop,
                                            std::optional<DeckIssue>& issue) noexcept {
    using namespace deck_detail;
    return guarded<DeckSelection>(source, issue, [&](DeckIssue& error) {
        auto bytes = files.lookup(parent, source, "nastran-deck");
        if (!bytes)
            throw bytes.error().code;
        auto owner = parent.identity();
        auto id = side.document().identity();
        auto p = side.parent();
        if (!owner || owner->source.value != p.source.value || owner->digest != p.digest ||
            owner->bytes != p.bytes || owner->envelope != p.envelope)
            throw Code::StaleGeneration;
        valid(id && id->envelope == Envelope::NastranSidecar);
        for (auto ref : parent.files())
            if (ref.id.value == source.value) {
                error.node = ref.node;
                return Reader({*owner, *id, source, ref.digest, ref.node}, limits, budget, stop,
                              error)
                    .run(*bytes, schema_detail::ExternalAccess::root(parent),
                         *side.document().root());
            }
        throw Code::InvalidInput;
    });
}
} // namespace uvlas::io
