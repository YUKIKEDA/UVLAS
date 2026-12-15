#pragma once

#include "pg_reference_arithmetic.hpp"

#include <array>
#include <cstdint>

namespace uvlas::structure::detail {

/// Keep analytic circle coefficients exact until the consumer selects its interval budget.
struct BeamCoefficient {
    ExactRational rational;
    bool times_pi = false;
};

using BeamVector = std::array<ExactRational, 3>;
using BeamMatrix3 = std::array<ExactRational, 9>;
using BeamMatrix = std::array<ExactRational, 36>;

enum class BeamSectionSymmetry : std::uint8_t {
    Exact,
    ArcScaledFrobenius ///< Candidate convention for the symmetry norm and correction.
};

struct BeamSectionData {
    std::array<BeamCoefficient, 36> stiffness;
    BeamCoefficient line_density;
    BeamVector center;
    std::array<BeamCoefficient, 9> centroid_inertia;
    std::array<ExactRational, 2> envelope;
    std::array<BeamCoefficient, 36> spatial_inertia;
    ExactRational stiffness_correction_squared;
    ExactRational inertia_correction_squared;
};

struct BeamIsotropicSection {
    ExactRational young, poisson, density;
    std::array<ExactRational, 2> shear_area;
};

[[nodiscard]] BeamSectionData beam_matrix_section(BeamMatrix, ExactRational line_density,
                                                  BeamVector, BeamMatrix3,
                                                  std::array<ExactRational, 2> envelope,
                                                  const ExactRational& arc_length,
                                                  BeamSectionSymmetry, ReferenceArithmetic&);

[[nodiscard]] BeamSectionData
beam_circle_section(const BeamIsotropicSection&, const ExactRational& radius, ReferenceArithmetic&);

[[nodiscard]] BeamSectionData beam_rectangle_section(const BeamIsotropicSection&,
                                                     const std::array<ExactRational, 2>& sides,
                                                     const ExactRational& torsion,
                                                     ReferenceArithmetic&);

void beam_scale_section(BeamSectionData&, const ExactRational& arc_scale, ReferenceArithmetic&);
/// Exact symmetric central inertia with positive moments and physical triangle bounds.
void check_beam_central_inertia(const BeamMatrix3&, ReferenceArithmetic&);
void check_beam_viscosity(const BeamMatrix&, ReferenceArithmetic&);

} // namespace uvlas::structure::detail
