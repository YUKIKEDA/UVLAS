#pragma once
#include "aero/test_wing_support.hpp"
#include "aero/wake.hpp"

#include <Eigen/Geometry>
#include <boost/math/quadrature/gauss.hpp>

namespace uvlas::aero::wake_test {
using namespace uvlas::aero::wing_test;
constexpr GrowthLimits budget{
    18,
    {100000, 100000},
    {{P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
inline GrowthModel model(Transport mode = Transport::Prescribed) {
    return {{17}, 11, {1, 0}, {.75, 0}, mode};
}
inline Position wind(Ord t) {
    return std::array{xyz(1, 0, 0), xyz(1.5, 0, .25), xyz(2, 0, .875)}.at(t);
}
inline double strength(Ord t, Ord wing, Ord j) {
    return (wing ? -1. : 1.) *
           (.25 + .125 * static_cast<double>(j) + .375 * static_cast<double>(t));
}
inline PointId node(Ord wing, Ord i, Ord j) {
    return {100 * wing + 10 * i + j};
}
inline Position grid(Ord t, Ord wing, Ord i, Ord j) {
    return xyz(static_cast<double>(i), static_cast<double>(3 * wing + j),
               (wing ? -1. : 1.) * static_cast<double>(i * t * (j + 1)) / 32.);
}
struct Frame {
    Contact::Owner bound;
    std::vector<BoundStrength> gamma;
    Ord step;
    explicit Frame(Ord t, bool opposite = false) : step(t) {
        Wing mesh;
        for (Ord w : {0u, 1u}) {
            for (Ord i : {0u, 1u})
                for (Ord j : {0u, 1u, 2u})
                    mesh.points.push_back(
                        {node(w, i, j), {5}, 1, grid(0, w, i, j), grid(t, w, i, j)});
            for (Ord j : {0u, 1u}) {
                const auto a = node(w, 0, j), b = node(w, 0, j + 1), c = node(w, 1, j + 1),
                           d = node(w, 1, j);
                const FaceId f{10 * w + j};
                Quad q{{FacetId{2 * f.value}, FacetId{2 * f.value + 1}},
                       {a, b, c, d},
                       {mesh.edge(a, b), mesh.edge(b, c), mesh.edge(c, d), mesh.edge(d, a)},
                       mesh.edge(a, c)};
                mesh.faces.push_back({f, Bound{}, q});
                mesh.te.push_back({q.boundary[2].id, opposite && w ? -1 : 1});
                gamma.push_back({f, {strength(t, w, j), 0}});
            }
        }
        std::ranges::reverse(gamma);
        mesh.prepare();
        bound = mesh.contact;
    }
    BoundFrame input() const {
        return {bound, gamma, wind(step), {step}, {17}, 11};
    }
};
// h=1. The first step integrates the two endpoint winds. On step
// two, the oldest row moves (1.75,0,.625) by BDF2; the newest
// moves (1.75,0,.5625) by trapezoidal quadrature.
inline Position material(Ord t, Ord epoch, Ord wing, Ord j) {
    auto p = grid(epoch, wing, 1, j);
    p[0].hi += epoch ? 1.75 : t == 1 ? 1.25 : 3.;
    p[2].hi += epoch ? .5625 : t == 1 ? .125 : .75;
    return p;
}
inline std::vector<MaterialPosition> proposal(Ord t) {
    std::vector<MaterialPosition> x;
    for (Ord e = 0; e < t; ++e)
        for (Ord w : {0u, 1u})
            for (Ord j : {0u, 1u, 2u})
                x.push_back({{node(w, 1, j), {e}}, material(t, e, w, j)});
    std::ranges::reverse(x);
    return x;
}
inline WakeGrowth::Owner value(uvlas::numeric::Result<WakeGrowth::Owner> v) {
    if (!v)
        FAIL("wake " << static_cast<int>(v.error().code) << " " << v.error().operation.data());
    return *v;
}
using Vec = Eigen::Vector3d;
inline Vec to_vec(const Position& p) {
    return {p[0].hi, p[1].hi, p[2].hi};
}
// Integrate the regularized doublet density over each physical
// triangle directly, without the contour/sheet decomposition.
template <unsigned N>
Vec integral(Vec p, Vec a, Vec b, Vec c, double ma, double mb, double mc) {
    using Gauss = boost::math::quadrature::gauss<double, N>;
    const Vec normal = (b - a).cross(c - a);
    const auto entries = [](Vec v) { return std::array{v.x(), v.y(), v.z()}; };
    const auto n = entries(normal), pa = entries(p - a), ab = entries(b - a), ac = entries(c - a);
    constexpr double e2 = .75 * .75;
    Vec result;
    for (Ord k = 0; k < 3; ++k)
        result[static_cast<int>(k)] = Gauss::integrate(
            [&](double u) {
                return Gauss::integrate(
                    [&](double s) {
                        const double v = (1 - u) * s;
                        std::array<double, 3> r{};
                        double rr = 0, rn = 0;
                        for (Ord i = 0; i < 3; ++i) {
                            r[i] = pa[i] - u * ab[i] - v * ac[i];
                            rr += r[i] * r[i];
                            rn += r[i] * n[i];
                        }
                        const double mu = ma + u * (mb - ma) + v * (mc - ma);
                        return (1 - u) * mu * ((rr - 2 * e2) * n[k] - 3 * r[k] * rn) /
                               (4 * std::numbers::pi * std::pow(rr + e2, 2.5));
                    },
                    0., 1.);
            },
            0., 1.);
    return result;
}
template <unsigned N>
Vec field(Vec p, Ord t, std::span<const MaterialPosition> x = {},
          double (*coefficient)(Ord, Ord, Ord) = strength) {
    Vec u = to_vec(wind(t));
    auto add = [&](Position a, Position b, Position c, Position d, double left, double right) {
        u += integral<N>(p, to_vec(a), to_vec(c), to_vec(b), left, right, left);
        u += integral<N>(p, to_vec(a), to_vec(d), to_vec(c), left, right, right);
    };
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u}) {
            const auto g = coefficient(t, w, j);
            add(grid(t, w, 0, j), grid(t, w, 0, j + 1), grid(t, w, 1, j + 1), grid(t, w, 1, j), g,
                g);
            const auto point = [&](Ord e, Ord k) {
                if (e == t)
                    return grid(t, w, 1, k);
                if (x.empty())
                    return material(t, e, w, k);
                return x[x.size() - 1 - (6 * e + 3 * w + k)].position;
            };
            for (Ord e = 0; e < t; ++e)
                add(point(e + 1, j), point(e + 1, j + 1), point(e, j + 1), point(e, j),
                    coefficient(e + 1, w, j), coefficient(e, w, j));
        }
    return u;
}
inline Vec oracle(Position x, Ord t, std::span<const MaterialPosition> points = {}) {
    const auto u = field<32>(to_vec(x), t, points);
    REQUIRE((u - field<48>(to_vec(x), t, points)).norm() < 1e-12);
    return u;
}
} // namespace uvlas::aero::wake_test
