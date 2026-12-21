#pragma once
#include "aero/kinematics.hpp"
#include "aero/p1_vector.hpp"
namespace uvlas::aero::detail::p1vector {
inline V current_speed(const Kinematics& mapping, std::size_t i) {
    V v{};
    for (std::size_t k = 0; k < 3; ++k) {
        const auto entry = mapping.velocity(static_cast<numeric::Index>(3 * i + k));
        if (!entry)
            throw entry.error();
        Integer magnitude = 0;
        for (std::size_t j = entry->limbs.size(); j > 0; --j) {
            magnitude <<= 32;
            magnitude += entry->limbs[j - 1];
        }
        const int exponent = -4296 + 32 * static_cast<int>(entry->first);
        v[k] = p1::from_grid(magnitude * entry->sign, exponent);
    }
    return v;
}
} // namespace uvlas::aero::detail::p1vector
