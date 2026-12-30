#pragma once

#include <cstdint>

namespace uvlas::coupled::j1 {
// The simultaneous acceleration, multiplier and circulation derivative solve
// charges three dense square arrays. Test the size before squaring it.
[[nodiscard]] constexpr bool fits_initial_system(std::uint64_t dimension,
                                                 std::uint64_t bytes) noexcept {
    return dimension != 0 && dimension <= bytes / sizeof(double) / dimension / 3;
}
} // namespace uvlas::coupled::j1
