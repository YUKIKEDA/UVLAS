#pragma once
#include "io/nastran_detail.hpp"
#include "io/si_read.hpp"

#include <string>

namespace uvlas::io::deck_detail {
inline bool same(InputDocument::Identity a, InputDocument::Identity b) {
    return a.source.value == b.source.value && a.bytes == b.bytes && a.digest == b.digest &&
           a.envelope == b.envelope;
}
inline Text field(const BulkCard& c, Size i) {
    return i < c.data.size() ? c.data[i].text : Text{};
}

inline Units deck_units(const DeckSelection& deck, const CheckedJson& table) {
    const auto id = table.document().identity();
    const auto root = table.document().root();
    if (!id || !root || deck.bytes().empty() || !same(deck.origin().parent, table.parent()) ||
        !same(deck.origin().sidecar, *id))
        throw Code::StaleGeneration;
    return read_detail::read_units(*root);
}
inline Rational deck_scalar(Text v, Units units, Dimension dimension, const ExternalLimits& cap) {
    admit(v.size() <= cap.token.bytes);
    auto value = decimal(v);
    if (!value.sign)
        return 0;
    auto last = std::find(value.digits.begin(), value.digits.end(), char{});
    std::string token;
    if (value.sign < 0)
        token.push_back('-');
    token.append(value.digits.begin(), last);
    token.push_back('e');
    token += std::to_string(value.exponent - static_cast<int>(last - value.digits.begin()));
    auto recipe = SiRecipe::make(DecimalLiteral{token}, units, dimension, cap.token);
    if (!recipe)
        throw recipe.error().code;
    auto exact = recipe->materialize(cap.exact);
    if (!exact)
        throw exact.error().code;
    return std::move(*exact);
}
} // namespace uvlas::io::deck_detail
