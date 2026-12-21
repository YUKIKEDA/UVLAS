#include "io/si_value.hpp"

#include "io/si_indexed.hpp"
#include "io/si_interval.hpp"
#include "io/si_read.hpp"

#include <charconv>
#include <new>

namespace uvlas::io {
namespace read_detail {
using numeric::Code;
using numeric::Result;
using Text = std::string_view;

template <class T>
T take(Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
Text text(NodeView object, Text key) {
    auto member = object.find(key);
    if (member) {
        const auto value = member->value();
        if (const auto* ptr = std::get_if<Text>(&value))
            return *ptr;
    }
    throw Code::InvalidInput;
}
template <class E, std::size_t N>
E unit(Text name, const Text (&names)[N]) {
    for (std::size_t i = 0; i < N; ++i)
        if (name == names[i])
            return static_cast<E>(i);
    throw Code::InvalidInput;
}
Units read_units(NodeView root) {
    auto units = root.find("units");
    if (!units || units->size() != 4 || !std::holds_alternative<ObjectTag>(units->value()))
        throw Code::InvalidInput;
    return {unit<Length>(text(*units, "length"), {"m", "mm", "cm", "km", "in", "ft"}),
            unit<Mass>(text(*units, "mass"), {"kg", "g", "t", "lbm"}),
            unit<Time>(text(*units, "time"), {"s", "ms", "min"}),
            unit<Angle>(text(*units, "angle"), {"rad", "deg"})};
}

SiRecipe read_value(NodeView field, Units units, Dimension dim, TokenLimits limits) {
    auto value = field.value();
    if (const auto* token = std::get_if<DecimalToken>(&value))
        return take(SiRecipe::make(DecimalLiteral{token->spelling}, units, dim, limits));
    if (std::holds_alternative<ObjectTag>(value) && field.size() == 2)
        return take(
            SiRecipe::make(CaseFraction{text(field, "numerator"), text(field, "denominator")},
                           units, dim, limits));
    // Native integer callbacks preserve the lexeme's sign, including -0.
    std::array<char, 21> buffer{};
    auto integer = [&](auto x) {
        auto [end, ec] = std::to_chars(buffer.data(), buffer.data() + buffer.size(), x);
        if (ec != std::errc{})
            throw Code::InvalidInput;
        return Text{buffer.data(), end};
    };
    Text token;
    if (auto* signed_value = std::get_if<std::int64_t>(&value))
        token = *signed_value == 0 ? Text{"-0"} : integer(*signed_value);
    else if (auto* unsigned_value = std::get_if<std::uint64_t>(&value))
        token = integer(*unsigned_value);
    else
        throw Code::InvalidInput;
    return take(SiRecipe::make(DecimalLiteral{token}, units, dim, limits));
}
} // namespace read_detail
using namespace read_detail;

Result<ConvertedQuantity> convert_quantity(const InputDocument& source, const SiRows& request,
                                           NodeView field, QuantityLimits limits,
                                           std::stop_token cancel) noexcept {
    return read_detail::convert_at(source, request, field, {}, limits, cancel);
}
Result<ConvertedQuantity> read_detail::convert_at(const InputDocument& source,
                                                  const SiRows& request, NodeView field,
                                                  std::optional<std::size_t> index,
                                                  QuantityLimits limits,
                                                  std::stop_token cancel) noexcept try {
    if (cancel.stop_requested())
        throw Code::Cancelled;
    const auto original = source.identity(), matched = request.source();
    if (!original || !matched || !source.owns(field) ||
        original->source.value != matched->source.value || original->bytes != matched->bytes ||
        original->digest != matched->digest || original->envelope != Envelope::Case)
        throw Code::InvalidInput;
    auto rows = request.rows();
    if (index) {
        if (*index >= rows.size())
            throw Code::InvalidInput;
        rows = rows.subspan(*index, 1);
    }
    for (const auto& row : rows) {
        if (cancel.stop_requested())
            throw Code::Cancelled;
        if (!limits.work)
            throw Code::ResourceExceeded;
        --limits.work;
        if (row.field_ordinal != field.ordinal())
            continue;
        auto recipe = read_value(field, read_units(*source.root()), row.dimension, limits.token);
        auto scale = take(SiRecipe::requirement(row.scale, row.dimension, limits.token));
        auto absolute = take(SiRecipe::requirement(row.absolute, {}, limits.token));
        auto relative = take(SiRecipe::requirement(row.relative, {}, limits.token));
        auto value =
            take(interval_detail::certify(recipe, scale, absolute, relative, limits, cancel));
        if (cancel.stop_requested())
            throw Code::Cancelled;
        return ConvertedQuantity{*original,
                                 field.ordinal(),
                                 std::move(recipe),
                                 std::move(scale),
                                 std::move(absolute),
                                 std::move(relative),
                                 value};
    }
    throw Code::InvalidInput;
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "si.convert"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "si.convert"});
} catch (...) {
    return std::unexpected(numeric::Failure{Code::InvalidInput, "si.convert"});
}
} // namespace uvlas::io
