#pragma once
#include "io/schema.hpp"

#include <charconv>
namespace uvlas::io::schema_detail {
using Text = std::string_view;
using Size = std::size_t;
using numeric::Code;
inline void check(bool condition) {
    if (!condition)
        throw Code::InvalidInput;
}
inline void admit(bool condition) {
    if (!condition)
        throw Code::ResourceExceeded;
}
template <class T>
bool is(NodeView view) {
    return std::holds_alternative<T>(view.value());
}
inline NodeView field(NodeView node, Text key) {
    auto child = node.find(key);
    if (!child)
        throw Code::InvalidInput;
    return *child;
}
inline Text text(NodeView value) {
    auto v = value.value();
    if (auto* p = std::get_if<Text>(&v))
        return *p;
    throw Code::InvalidInput;
}
inline Text tag(NodeView node, Text key = "kind") {
    return text(field(node, key));
}
inline SourceDigest parse_digest(Text hex) {
    SourceDigest digest{};
    check(hex.size() == 2 * digest.size() &&
          hex.find_first_not_of("0123456789abcdef") == Text::npos);
    for (auto& b : digest) {
        const auto parsed = std::from_chars(hex.data(), hex.data() + 2, b, 16);
        check(parsed.ec == std::errc{} && parsed.ptr == hex.data() + 2);
        hex.remove_prefix(2);
    }
    return digest;
}
struct Field {
    Text name, type;
    bool optional, has_files;
};
struct Record {
    Text family, variant, selector, choices;
    Size first, count;
};
enum class Components {
    Uniform,
    Reaction,
    BeamLocal,
    Strain,
    BeamMatrix,
    SupportMatrix,
    Explicit,
    Restart
};
struct Context {
    Dimension d{};
    Size extent{};
    Components components = Components::Uniform;
    Size row = 0;
    std::optional<NodeView> layout{};
    Text role{};
};
[[nodiscard]] std::int64_t integer(NodeView node);
[[nodiscard]] Dimension dimension(Text id, Dimension variable = {});
[[nodiscard]] Context observation(NodeView node);
[[nodiscard]] Context member(const Record& record, NodeView node, Text name, Context context);
[[nodiscard]] Context element(Context ctx, Size index);
} // namespace uvlas::io::schema_detail
