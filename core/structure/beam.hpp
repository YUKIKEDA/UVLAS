#pragma once
#include "numeric/failure.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <array>
#include <cstdint>
#include <span>
#include <string>

namespace uvlas::structure::beam {
// Retain section responses and anchor coordinates in the same precision.
using Real = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<90>>;
template <std::size_t N>
using Vector = std::array<Real, N>;
template <std::size_t N>
using Matrix = std::array<Vector<N>, N>;
using Point = Vector<3>;
using Twist = Vector<6>;
using Increment = Vector<12>;

// A stored orientation, never an accumulated rotation vector.
class Rotation {
public:
    Rotation() = default;
    static numeric::Result<Rotation> exponential(const Point&) noexcept;
    const Vector<4>& quaternion() const& noexcept {
        return q_;
    }
    const Vector<4>& quaternion() const&& = delete;

private:
    Vector<4> q_{1, 0, 0, 0};
};
struct Frame {
    Point origin;
    Rotation orientation;
};
using Nodes = std::array<Frame, 2>;

// SI section calibrated per metre of physical arc length. The eccentric
// centre and inertia about it are expressed in the material frame.
struct Section {
    Matrix<6> stiffness;
    Real line_mass;
    Point centre;
    Matrix<3> inertia;
    Real half_y, half_z;
    Twist initial_strain;
    Real residual_energy;
    std::string source;
    bool free_warping;
};
struct Rectangle {
    Real width, height, density, young, poisson;
    Real shear_area_y, shear_area_z;
    std::string source;
};
// Centred isotropic rectangle, free Saint-Venant warping. No default
// effective shear areas, residual strain or locked warping parameter.
[[nodiscard]] numeric::Result<Section> rectangular_section(const Rectangle&) noexcept;
struct Elastic {
    Twist strain, resultant;
    Real energy;
    Increment force;
    Matrix<12> tangent;
};
struct PointResponse {
    Point position;
    Matrix<3> rotation;
    // Columns in global translation and right-local rotation coordinates.
    std::array<Point, 12> translation, spin;
    Point velocity, angular_velocity, convective_acceleration, angular_bias;
    [[nodiscard]] numeric::Result<Increment> pullback(const Point& force,
                                                      const Point& body_couple) const noexcept;
};
struct Inertia {
    Matrix<12> mass;
    Increment bias;
    Real energy;
};
struct Station {
    Real coordinate, weight;
};
// Norm of the linear part of Log(g0^-1 g1), the physical length
// of the adopted constant-body-twist interpolation.
[[nodiscard]] numeric::Result<Real> arc_length(const Nodes&) noexcept;
class Element {
public:
    // Physical arc length per unit of the supplied material coordinate.
    static numeric::Result<Element> prepare(const Nodes&, const Real& length, const Real& arc_scale,
                                            const Section&) noexcept;
    numeric::Result<Elastic> evaluate(const Nodes&) const noexcept;
    numeric::Result<PointResponse> point(const Nodes&, const Real& coordinate, const Real& y,
                                         const Real& z, const Increment& velocity) const noexcept;
    // Rigid attachment p+R*eta, not a material point in the section.
    // eta can have an axial component. All offset derivatives stay local.
    numeric::Result<PointResponse> attachment(const Nodes&, const Real& coordinate,
                                              const Point& eta,
                                              const Increment& velocity) const noexcept;
    // The caller owns the quadrature rule on [0,L]. No implicit point masses.
    numeric::Result<Inertia> inertia(const Nodes&, const Increment& velocity,
                                     std::span<const Station>) const noexcept;

private:
    Element() = default;
    Section section_{};
    Real length_{};
    Twist reference_{};
};
} // namespace uvlas::structure::beam
