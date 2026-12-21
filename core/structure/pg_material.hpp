#pragma once
#include "structure/pg_reference.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

#include <string>
#include <variant>

namespace uvlas::structure::shell {
using Scalar = boost::multiprecision::number<boost::multiprecision::cpp_bin_float<90>>;
template <std::size_t N>
using Vector = std::array<Scalar, N>;
template <std::size_t N>
using Square = std::array<Vector<N>, N>;
using Vec = Vector<3>;
using Tensor = Square<3>;
using Mandel = Vector<6>;
using Elasticity = Square<6>;
struct Isotropic {
    Scalar young, poisson;
};
struct Orthotropic {
    Vec young, nu12_13_23, shear23_13_12;
};
struct Effective {
    Elasticity mandel;
    std::string source;
};
struct Fibre {
    Vec direction;
};
struct Layer {
    std::uint64_t id;
    Scalar density;
    std::variant<Isotropic, Orthotropic, Effective> law;
    std::variant<Fibre, Tensor> axes;
    Mandel initial; // additive Green in the fixed material basis
};
struct Stress {
    Tensor deformation, second_piola, first_piola, cauchy, delta_piola;
    Mandel elastic;
    Scalar energy, determinant, symmetry_error;
    std::uint64_t layer;
};
struct Action {
    std::vector<Vec> force, tangent, mass;
    std::vector<Stress> stress;
    Scalar energy;
};
// Positions are absolute Cartesian PG coefficients. Tangent and mass act
// on the supplied direction; the reference axes and quadrature are fixed.
struct State {
    std::span<const Vec> position, direction;
};
struct Limits {
    std::uint64_t bytes, visits;
};
numeric::Result<Action> evaluate(const PgSamples&, std::span<const Rational> mapped_weights,
                                 std::span<const Layer>, State, Limits,
                                 const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure::shell
