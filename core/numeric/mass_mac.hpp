#pragma once
#include "numeric/known_spectrum.hpp"

#include <boost/multiprecision/cpp_int.hpp>

namespace uvlas::numeric {
// Components are physical displacement samples in the SAME material
// quadrature layout. Weights are positive mass contributions per component,
// never a replacement diagonal for the generalized-coordinate mass matrix.
struct ModeSamples {
    std::uint64_t layout;
    std::span<const Multiplier> components;
};
// Return all interchangeable matches, not a frequency ordering. The caller
// still needs load, eigenvalue, subspace and physical coverage checks.
[[nodiscard]] Result<std::vector<RootGroup>>
mass_mac_groups(std::span<const ModeSamples> previous, std::span<const ModeSamples> current,
                std::uint64_t layout, std::span<const WordPair> masses,
                const boost::multiprecision::cpp_rational& minimum, SearchLimits limits,
                const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::numeric
