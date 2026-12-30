#pragma once
#include "io/nastran.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
/// Caller supplies the SI definition of one isotropic layer and every physical
/// thickness vertex of the matching shell domain.
struct IsotropicLayerSi {
    std::uint64_t shell, material;
    Rational young, poisson, density;
    std::span<const Rational> full_thickness;
};
struct Mat1Si {
    std::uint64_t mid, material;
    std::optional<Rational> young, shear, poisson, density;
};
struct DeckLayerSi {
    std::uint64_t element{}, pid{};
    std::optional<Rational> full_thickness;
    std::optional<Mat1Si> membrane, bending, transverse_shear, coupling;
};
/// Compare explicit declarations in the selected shell only. Omitted fields
/// remain absent. This is not a certificate of PG surface coverage.
[[nodiscard]] numeric::Result<numeric::Array<DeckLayerSi>>
nastran_material(const DeckSelection&, const CheckedJson&, const IsotropicLayerSi&, ExternalLimits,
                 DocumentBudget&, std::stop_token = {}) noexcept;
} // namespace uvlas::io
