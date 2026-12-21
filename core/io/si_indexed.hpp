#pragma once
#include "io/si_value.hpp"
namespace uvlas::io::read_detail {
// A catalog traversal already knows the matched row. Verify its original
// document and ordinal before use. Arbitrary lookups supply no index.
[[nodiscard]] numeric::Result<ConvertedQuantity>
convert_at(const InputDocument&, const SiRows&, NodeView, std::optional<std::size_t> index,
           QuantityLimits, std::stop_token) noexcept;
} // namespace uvlas::io::read_detail
