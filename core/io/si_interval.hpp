#pragma once
#include "io/si_value.hpp"
namespace uvlas::io::interval_detail {
[[nodiscard]] numeric::Result<ScaledValue> certify(const SiRecipe& source, const SiRecipe& scale,
                                                   const SiRecipe& absolute,
                                                   const SiRecipe& relative, QuantityLimits limits,
                                                   std::stop_token cancel) noexcept;
}
