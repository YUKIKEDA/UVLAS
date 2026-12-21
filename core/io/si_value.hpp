#pragma once
#include "io/si_map.hpp"
#include "numeric/precision.hpp"

namespace uvlas::io {
struct QuantityLimits {
    TokenLimits token;
    ExactLimits exact;
    std::uint64_t work;
};
/// SI value lies in 2^exponent * (center +/- radius). Never add the two
/// words into a double or drop the exponent when handing this to a consumer.
struct ScaledValue {
    std::variant<double, numeric::WordPair> center;
    double radius;
    std::int64_t exponent;
};
/// A single conversion, with its own input spelling and SI conditions.
/// This does not qualify other fields or the assembled Case.
struct ConvertedQuantity {
    InputDocument::Identity source;
    std::int64_t field;
    SiRecipe original, scale, absolute, relative;
    ScaledValue value;
};
[[nodiscard]] numeric::Result<ConvertedQuantity>
convert_quantity(const InputDocument& source, const SiRows& request, NodeView field,
                 QuantityLimits limits, std::stop_token cancel) noexcept;
} // namespace uvlas::io
