#pragma once

#include "aero/scatter.hpp"

namespace uvlas::aero::detail {
// Prescribed rectangular wing and attached strip in a uniformly translating
// frame. Chord +x, span +y, leading edge x=0, midspan y=0.
struct SteadyWakeClosure {};
struct PrescribedTail {
    std::span<const numeric::WordPair> strength;
};
struct SteadyPlate {
    std::size_t chordwise, spanwise;
    double chord, span, wake_length, density;
    numeric::WordPair radius;
    Position wind, translation, origin;
    std::variant<SteadyWakeClosure, PrescribedTail> wake;
};
struct SteadyLimits {
    std::size_t max_panels;
    ContactLimits contact;
    ScatterAccuracy induction;
    double matrix_absolute, velocity_scale, load_width;
};
using EnclosedVector = std::array<P1Enclosure, 3>;
struct EdgeLoad {
    EdgeId edge;
    PointId first, last;
    EnclosedVector induced, force;
};
struct SteadySolution {
    Contact::Owner geometry;
    std::vector<double> circulation; // face id = i*spanwise+j
    std::vector<P1Enclosure> residual;
    std::vector<EdgeLoad> loads;
    std::vector<EnclosedVector> nodal_force; // bound vertex IDs only
    EnclosedVector force, moment;
    P1Enclosure translation_power;
    P1Usage usage{};
};
[[nodiscard]] numeric::Result<P1Cost> plan_plate_induction(const SteadyPlate&) noexcept;
[[nodiscard]] numeric::Result<SteadySolution> solve_plate(const SteadyPlate&, const SteadyLimits&,
                                                          std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
