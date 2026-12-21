#pragma once
#include "io/schema_detail.hpp"

#include <algorithm>
namespace uvlas::io::schema_detail {
// The host limits govern the first parse. Only a checked Case may tighten
// them. Do not apply the Case host cap to the independent SI host cap.
inline InputLimits apply_quotas(const InputDocument& document, InputLimits si) {
    auto input = field(field(*document.root(), "resources"), "input");
    const auto get = [&](Text name) {
        auto value = integer(field(input, name));
        check(value >= 0);
        return static_cast<std::uint64_t>(value);
    };
    const InputLimits q{get("maximum_source_bytes"),
                        get("maximum_depth"),
                        get("maximum_nodes"),
                        get("maximum_members"),
                        get("maximum_decoded_string_bytes"),
                        get("maximum_decimal_token_bytes"),
                        get("maximum_total_text_bytes"),
                        si.mode,
                        si.parser_bytes};
    admit(document.within_quotas(q));
    return {std::min(si.source, q.source),
            std::min(si.depth, q.depth),
            std::min(si.nodes, q.nodes),
            std::min(si.members, q.members),
            std::min(si.string_bytes, q.string_bytes),
            std::min(si.decimal_bytes, q.decimal_bytes),
            std::min(si.text_bytes, q.text_bytes),
            si.mode,
            si.parser_bytes};
}
} // namespace uvlas::io::schema_detail
