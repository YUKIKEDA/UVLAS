#pragma once

#include <cfenv>
#include <cstdint>
#if defined(_M_X64) || defined(__x86_64__)
#include <xmmintrin.h>
#else
#include <bit>
#include <limits>
#endif

namespace uvlas::core {

enum class FloatingPointRounding : std::uint8_t { Nearest, Downward, Upward, TowardZero, Unknown };

/// Current-thread rounding and subnormal handling. On x64 the binary64 mode is
/// read separately because it can differ from the C environment's reported mode.
struct FloatingPointEnvironment {
    FloatingPointRounding c_rounding;
    FloatingPointRounding binary64_rounding;
    bool flush_to_zero;
    bool denormals_are_zero;

    [[nodiscard]] constexpr bool supports_error_free_arithmetic() const noexcept {
        return c_rounding == FloatingPointRounding::Nearest &&
               binary64_rounding == FloatingPointRounding::Nearest && !flush_to_zero &&
               !denormals_are_zero;
    }

    bool operator==(const FloatingPointEnvironment&) const = default;
};

/// Observe the live environment; an x64 read leaves rounding, masks and flags unchanged.
[[nodiscard]] inline FloatingPointEnvironment current_floating_point_environment() noexcept {
    using Rounding = FloatingPointRounding;
    auto c_rounding = Rounding::Unknown;
    switch (std::fegetround()) {
    case FE_TONEAREST:
        c_rounding = Rounding::Nearest;
        break;
    case FE_DOWNWARD:
        c_rounding = Rounding::Downward;
        break;
    case FE_UPWARD:
        c_rounding = Rounding::Upward;
        break;
    case FE_TOWARDZERO:
        c_rounding = Rounding::TowardZero;
        break;
    default:
        break;
    }
#if defined(_M_X64) || defined(__x86_64__)
    constexpr Rounding rounding_modes[] = {Rounding::Nearest, Rounding::Downward, Rounding::Upward,
                                           Rounding::TowardZero};
    const unsigned control = _mm_getcsr();
    return {c_rounding, rounding_modes[(control & _MM_ROUND_MASK) >> 13U],
            (control & _MM_FLUSH_ZERO_MASK) != 0, (control & 0x0040U) != 0};
#else
    const volatile double normal = std::numeric_limits<double>::min();
    const volatile double half = 0.5;
    const volatile double subnormal = std::numeric_limits<double>::denorm_min();
    const volatile double scale_to_normal = 0x1p1023;
    const double produced = normal * half;
    const double consumed = subnormal * scale_to_normal;
    return {c_rounding, c_rounding, std::bit_cast<std::uint64_t>(produced) != 0x0008000000000000ULL,
            std::bit_cast<std::uint64_t>(consumed) != 0x3cc0000000000000ULL};
#endif
}

} // namespace uvlas::core
