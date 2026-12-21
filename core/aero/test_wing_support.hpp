#pragma once
#include "aero/wing.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
namespace uvlas::aero::wing_test {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::Index;
using Ord = std::size_t;
constexpr double rad = std::numbers::pi / 180;
inline Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
inline double center(P1Enclosure x) {
    return std::ldexp(x.center.hi + x.center.lo, x.exponent);
}
constexpr WingLimits limits{{128ULL << 20, 16ULL << 20, 2000, 10'000'000, 2'000'000, 40'000'000},
                            Admission::Estimate,
                            1e-9,
                            20.,
                            1e-6};
struct Wing {
    std::vector<Point> points;
    std::vector<Face> faces;
    std::vector<Edge> edges;
    std::map<std::pair<PointId, PointId>, EdgeId> ids;
    std::vector<DirectedEdge> te;
    std::vector<Station> stations;
    std::vector<Position> rates;
    Topology::Owner top;
    Contact::Owner contact;
    Kinematics::Owner mapping;
    DirectedEdge edge(PointId a, PointId b) {
        const auto key = std::minmax(a, b);
        auto [it, added] = ids.emplace(key, EdgeId{1000 + 3 * edges.size()});
        if (added)
            edges.push_back({it->second, key.second, key.first});
        return {it->second, a > b ? 1 : -1};
    }
    void mesh(Ord m, Ord n, double dihedral, double wake = 128., double shift = 0.) {
        const Ord start = points.size();
        const auto cosine = [](Ord i, Ord count) {
            return (.5 - .5 * std::cos(std::numbers::pi * static_cast<double>(i) /
                                       static_cast<double>(count)));
        };
        const auto y = [&](Ord j) {
            return j <= n / 2 ? -4. + 4. * cosine(j, n / 2) : 4. * cosine(j - n / 2, n / 2);
        };
        const auto sweep = std::tan(35 * rad), tilted = std::tan(dihedral * rad);
        const auto position = [&](double t, double s, double offset = 0.) {
            return xyz(shift + std::abs(s) * sweep + t * (1.5 - .225 * std::abs(s)) + offset, s,
                       std::abs(s) * tilted);
        };
        const auto id = [&](Ord i, Ord j) { return PointId{11 + 2 * (start + i * (n + 1) + j)}; };
        for (Ord i = 0; i <= m + 1; ++i) {
            const double x = i < m ? .75 * cosine(i, m) + .25 * cosine(i + 1, m) : 1.;
            for (Ord j = 0; j <= n; ++j) {
                auto p = position(x, y(j), i == m + 1 ? wake : 0.);
                points.push_back({id(i, j), {8}, 1, p, p});
            }
        }
        for (Ord i = 0; i <= m; ++i)
            for (Ord j = 0; j < n; ++j) {
                const auto a = id(i, j), b = id(i, j + 1), c = id(i + 1, j + 1), d = id(i + 1, j);
                const FaceId f{31 + 5 * faces.size()};
                const Quad q{{FacetId{2 * f.value + 1}, FacetId{2 * f.value}},
                             {a, b, c, d},
                             {edge(a, b), edge(b, c), edge(c, d), edge(d, a)},
                             edge(a, c)};
                faces.push_back({f, i == m ? Role{Wake{{j}}} : Role{Bound{}}, q});
                if (i == m) {
                    te.push_back({q.boundary[0].id, 1});
                } else {
                    const double t = .25 * cosine(i, m) + .75 * cosine(i + 1, m),
                                 s = .5 * (y(j) + y(j + 1)), side = s < 0 ? -1. : 1.;
                    stations.push_back({f,
                                        position(t, s),
                                        xyz(1.5 - .225 * std::abs(s), 0, 0),
                                        xyz(side * (sweep - .225 * t), 1, side * tilted),
                                        {}});
                }
            }
    }
    void prepare(bool move = false) {
        std::ranges::reverse(faces);
        std::ranges::reverse(edges);
        std::ranges::reverse(stations);
        auto built = Topology::build({points, edges, faces, te});
        REQUIRE(built);
        top = *built;
        auto checked = Contact::check(top, {10'000'000, 1'000'000});
        REQUIRE(checked);
        contact = *checked;
        std::vector<Dof> dofs;
        if (move)
            dofs.push_back({{101}, {5}, {1}, 0, {.25, 0}});
        std::vector<Index> offsets{0};
        std::vector<Derivative> coefficients;
        for (Ord i = 0; i < points.size(); ++i) {
            rates.push_back(move ? xyz(.125, 0, 0) : Position{});
            for (Ord k = 0; k < 3; ++k) {
                if (move && k == 2)
                    coefficients.push_back({{101}, {2., 0}});
                offsets.push_back(static_cast<Index>(coefficients.size()));
            }
        }
        if (move)
            for (auto& s : stations)
                s.surface_velocity = xyz(.125, 0, .5);
        auto kin = Kinematics::check(top, {dofs, offsets, coefficients, rates});
        REQUIRE(kin);
        mapping = *kin;
    }
    WingInput input(double angle = 1., double radius = 1e-8) const {
        return {contact,
                mapping,
                stations,
                {},
                xyz(20 * std::cos(angle * rad), 0, 20 * std::sin(angle * rad)),
                xyz(.375, 0, 0),
                {radius, 0},
                1.2};
    }
};
inline WingSolution solved(const WingInput& x, WingLimits budget = limits) {
    auto solution = solve_wing(x, budget);
    if (!solution)
        FAIL("wing " << static_cast<int>(solution.error().code) << " "
                     << solution.error().operation.data());
    return std::move(*solution);
}
} // namespace uvlas::aero::wing_test
