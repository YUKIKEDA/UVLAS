#pragma once
#include "numeric/known_spectrum.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <array>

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
// Same Cartesian basis on both sides. Supply the exact consistent action
// of one common mass operator, never its diagonal or rounded point samples.
struct MassField {
    using Triple = std::array<boost::multiprecision::cpp_rational, 3>;
    std::span<const Triple> real, imag, mass_real, mass_imag;
};
[[nodiscard]] Result<std::vector<RootGroup>>
mass_mac_groups(std::span<const MassField> previous, std::span<const MassField> current,
                const boost::multiprecision::cpp_rational& minimum, SearchLimits limits,
                std::uint64_t bits, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::numeric
