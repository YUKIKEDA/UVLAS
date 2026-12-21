#include "aero/wing.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::Index;
using Ord = std::size_t;
constexpr double rad = std::numbers::pi / 180;
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
double center(P1Enclosure x) {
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
WingSolution solved(const WingInput& x, WingLimits budget = limits) {
    auto solution = solve_wing(x, budget);
    if (!solution)
        FAIL("wing " << static_cast<int>(solution.error().code) << " "
                     << solution.error().operation.data());
    return std::move(*solution);
}
using Observations = std::array<double, 22>;
// Zero-angle derivative. At fixed geometry circulation scales with sin(alpha).
// Induced velocity times strength is even and drops out of the derivative.
Observations observe(const WingSolution& result, const WingSolution& reverse) {
    Observations observed{};
    const auto points = result.geometry->topology().input().points;
    REQUIRE(result.edges.size() == reverse.edges.size());
    const double scale = 2 * std::sin(rad) * std::cos(rad);
    for (Ord index = 0; index < result.edges.size(); ++index) {
        const auto& edge = result.edges[index];
        const auto& other = reverse.edges[index];
        REQUIRE(edge.edge == other.edge);
        const auto a = std::ranges::find(points, edge.first, &Point::id),
                   b = std::ranges::find(points, edge.last, &Point::id);
        REQUIRE(a != points.end());
        REQUIRE(b != points.end());
        const auto& p = a->current;
        const auto& q = b->current;
        const double dy = q[1].hi - p[1].hi;
        if (dy == 0)
            continue;
        const double slope = (center(edge.force[2]) - center(other.force[2])) / scale;
        observed[0] += slope;
        observed[1] += (.375 - .5 * (p[0].hi + q[0].hi)) * slope;
        const double low = std::min(p[1].hi, q[1].hi), hi = std::max(p[1].hi, q[1].hi);
        for (Ord j = 0; j < 20; ++j) {
            const double left = -4. + .4 * static_cast<double>(j);
            const double length = std::max(0., std::min(left + .4, hi) - std::max(left, low));
            observed[2 + j] += length / std::abs(dy) * slope;
        }
    }
    CHECK(std::abs(observed[0] - (center(result.force[2]) - center(reverse.force[2])) / scale) <
          1e-8);
    CHECK(std::abs(observed[1] - (center(result.moment[1]) - center(reverse.moment[1])) / scale) <
          1e-8);
    return observed;
}
TEST_CASE("FW-V01 and FW-V02 map to all independent AeroSandbox measurements",
          "[AE-03][UW-D01][UW-D05][V-AERO]") {
    std::ifstream stream(UVLAS_WING_REFERENCE);
    REQUIRE(stream.good());
    const auto reference = nlohmann::json::parse(stream);
    for (int d : {0, 5})
        for (auto [m, n] : {std::pair{4U, 12U}, std::pair{4U, 24U}, std::pair{8U, 24U}}) {
            CAPTURE(d, m, n);
            Wing wing;
            wing.mesh(m, n, d);
            wing.prepare();
            const auto result = solved(wing.input());
            const auto values = observe(result, solved(wing.input(-1)));
            const auto key = std::to_string(d) + "-" + std::to_string(m) + "-" + std::to_string(n);
            const auto expected = reference.at(key).get<Observations>();
            double maximum = 0, total = 0;
            for (Ord i = 0; i < 22; ++i) {
                const auto error = std::abs(values[i] / expected[i] - 1.);
                CAPTURE(i, values[i], expected[i], error);
                // Regression on these finite grids only, not a continuum estimate.
                REQUIRE(error < 1e-4);
                if (i >= 2)
                    CHECK(std::abs(values[i] / values[23 - i] - 1) < 1e-10);
                maximum = std::max(maximum, error);
                if (i >= 2)
                    total += values[i];
            }
            CHECK(std::abs(total / values[0] - 1) < 1e-12);
            if (m == 4 && n == 12) {
                Wing extended;
                extended.mesh(m, n, d, 256.);
                extended.prepare();
                const auto longer = observe(solved(extended.input()), solved(extended.input(-1)));
                double next = 0;
                for (Ord j = 0; j < values.size(); ++j)
                    next = std::max(next, std::abs(longer[j] / expected[j] - 1));
                CHECK(next < maximum * .3);
                std::cout << std::setprecision(15) << key << " 256m " << next << '\n';
            }
            std::cout << std::setprecision(15) << key << ' ' << maximum << ' '
                      << result.usage.edge_actions;
            for (double v : values)
                std::cout << ' ' << v;
            std::cout << '\n';
        }
}
TEST_CASE("Steady closed contours reproduce independent 75-digit circulation and full loads",
          "[AE-03][UI-D03][UW-D05][V-AERO]") {
    std::ifstream stream(UVLAS_SMALL_WING_REFERENCE);
    REQUIRE(stream.good());
    const auto reference = nlohmann::json::parse(stream);
    for (const auto& data : reference.at("cases")) {
        const auto d = data.at("dihedral_degrees").get<int>();
        CAPTURE(d);
        Wing wing;
        wing.mesh(2, 4, d, 32.);
        wing.prepare();
        const auto result = solved(wing.input(1, .001));
        REQUIRE(result.rows.size() == 8);
        REQUIRE(result.edges.size() == 18);
        REQUIRE(result.vertices.size() == 15);
        for (Ord i = 0; i < 8; ++i) {
            const double gamma = data.at("circulation_m2_s").at(i).get<double>();
            const auto& row = result.rows[i];
            CHECK(std::abs(gamma - row.circulation) < 2.e-10);
            CHECK(std::abs(center(row.residual)) + row.residual.radius < 2.e-10);
        }
        for (Ord i = 0; i < 3; ++i) {
            const double force = data.at("force_N").at(i).get<double>();
            const double moment = data.at("moment_Nm").at(i).get<double>();
            CHECK(std::abs(center(result.force[i]) - force) < 1e-11 * 1.2 * 400 * 8.4);
            CHECK(std::abs(center(result.moment[i]) - moment) <
                  1e-11 * 1.2 * 400 * 8.4 * 1.114285714285714);
        }
    }
}
TEST_CASE("Two interacting wings conserve nodal and generalized work under translation",
          "[AE-02][AE-03][UW-D05][UW-D06][V-MULTI]") {
    Wing wings;
    wings.mesh(1, 2, 5, 1.);
    wings.mesh(1, 2, 0, 1., 10.);
    wings.prepare(true);
    const auto result = solved(wings.input());
    REQUIRE(result.rows.size() == 4);
    REQUIRE(result.generalized.size() == 1);
    const auto load = center(result.generalized[0].force);
    CHECK(result.generalized[0].coordinate.value == 101);
    CHECK(std::abs(load - 2 * center(result.force[2])) < 1e-9);
    CHECK(std::abs(center(result.explicit_power) - .125 * center(result.force[0])) < 1e-9);
    CHECK(std::abs(center(result.power) - center(result.explicit_power) - .25 * load) < 1e-9);
    REQUIRE(result.vertices.size() == 12);
    std::array<double, 3> total{};
    for (const auto& vertex : result.vertices)
        for (Ord k = 0; k < 3; ++k)
            total[k] += center(vertex.force[k]);
    for (Ord k = 0; k < 3; ++k)
        CHECK(std::abs(center(result.force[k]) - total[k]) < 1e-9);

    Wing fixed;
    fixed.mesh(1, 2, 5, 1.);
    fixed.mesh(1, 2, 0, 1., 10.);
    fixed.prepare();
    auto stationary = fixed.input();
    stationary.wind[0].lo = -.125;
    stationary.wind[2].lo = -.5;
    const auto other = solved(stationary);
    for (Ord k = 0; k < 3; ++k) {
        CHECK(std::abs(center(result.force[k]) - center(other.force[k])) < 1e-9);
        CHECK(std::abs(center(result.moment[k]) - center(other.moment[k])) < 1e-9);
    }
    Wing isolated;
    isolated.mesh(1, 2, 5, 1.);
    isolated.prepare(true);
    const auto single = solved(isolated.input());
    CHECK(std::abs(single.rows[0].circulation - result.rows[0].circulation) > 1e-6);
    stationary.mapping = wings.mapping;
    auto stale = solve_wing(stationary, limits);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == Code::StaleGeneration);
}
TEST_CASE("Mapped wing budgets and contact qualification fail without mutating the inputs",
          "[AE-02][UW-D01][UI-D05][N4-08]") {
    Wing wing;
    wing.mesh(1, 2, 0, 8.);
    wing.prepare();
    const auto in = wing.input();
    const auto plan = plan_wing(in);
    REQUIRE(plan);
    auto tight = limits;
    tight.capacity = *plan;
    const auto first = solved(in, tight);
    CHECK(first.usage.queries == 9);
    CHECK(first.usage.query_steps > 0);
    CHECK(first.usage.query_steps <= plan->query_steps);
    // Ten surviving filaments, nine queries and five midpoint exclusions.
    CHECK(first.usage.edge_actions == 85);
    CHECK(first.usage.edge_actions <= plan->edge_actions);
    for (auto member : {&WingCost::workspace_bytes, &WingCost::output_bytes, &WingCost::queries,
                        &WingCost::query_steps, &WingCost::edge_actions, &WingCost::dense_work}) {
        auto budget = tight;
        --(budget.capacity.*member);
        const auto failed = solve_wing(in, budget);
        REQUIRE_FALSE(failed);
        CHECK(failed.error().code == Code::ResourceExceeded);
    }
    auto strict = tight;
    strict.admission = Admission::RequireProvenBound;
    auto failure = solve_wing(in, strict);
    REQUIRE_FALSE(failure);
    CHECK(failure.error().code == Code::Unsupported);
    std::stop_source cancel;
    cancel.request_stop();
    failure = solve_wing(in, tight, cancel.get_token());
    REQUIRE_FALSE(failure);
    CHECK(failure.error().code == Code::Cancelled);
    auto probe = wing.contact->qualify(MidpointSample{wing.te.front().id}, 10000);
    REQUIRE_FALSE(probe);
    CHECK(probe.error().failure.code == Code::Unsupported);
    probe = wing.contact->qualify(MidpointSample{first.edges.front().edge}, 0);
    REQUIRE_FALSE(probe);
    CHECK(probe.error().failure.code == Code::ResourceExceeded);
    const auto original = wing.stations[0];
    wing.stations[0].location = wing.points[0].current;
    failure = solve_wing(in, tight);
    REQUIRE_FALSE(failure);
    CHECK(failure.error().code == Code::GeometryInvalid);
    wing.stations[0] = original;
    wing.stations[0].span_tangent = original.chord_tangent;
    failure = solve_wing(in, tight);
    REQUIRE_FALSE(failure);
    wing.stations[0] = original;
    auto repeat = solved(in, tight);
    CHECK(repeat.usage.query_steps == first.usage.query_steps);
    for (Ord i = 0; i < first.rows.size(); ++i)
        CHECK(repeat.rows[i].circulation == first.rows[i].circulation);
}
TEST_CASE("Reversed wake transfer and aliased endpoints preserve circulation and nodal force",
          "[AE-02][UW-D01][UW-D05][UI-D05]") {
    Wing original, reversed;
    original.mesh(1, 2, 5, 8.);
    reversed.mesh(1, 2, 5, 8.);
    original.prepare();
    for (Ord i = 0; i < 2; ++i) {
        auto& q = std::get<Quad>(reversed.faces[i + 2].shape);
        const auto [a, b, c, d] = q.vertices;
        q.vertices = {b, a, d, c};
        q.boundary = {reversed.edge(b, a), reversed.edge(a, d), reversed.edge(d, c),
                      reversed.edge(c, b)};
        q.diagonal = reversed.edge(b, d);
        reversed.te[i].sign = -1;
    }
    auto alias = reversed.points[0];
    alias.alias_of = alias.id;
    alias.id = {800};
    reversed.points.push_back(alias);
    auto& q = std::get<Quad>(reversed.faces[0].shape);
    q.vertices[0] = alias.id;
    const auto old = q.boundary[0];
    const EdgeId id{900};
    reversed.edges.push_back({id, alias.id, q.vertices[1], old.id});
    q.boundary[0] = {id, 1};
    reversed.prepare();
    for (auto t : reversed.top->trailing())
        CHECK(t.transfer == -1);
    const auto a = solved(original.input()), b = solved(reversed.input());
    REQUIRE(a.rows.size() == b.rows.size());
    for (Ord i = 0; i < a.rows.size(); ++i)
        CHECK(std::abs(a.rows[i].circulation - b.rows[i].circulation) < 1e-11);
    REQUIRE(a.vertices.size() == b.vertices.size());
    for (Ord i = 0; i < a.vertices.size(); ++i)
        for (Ord j = 0; j < 3; ++j)
            CHECK(std::abs(center(a.vertices[i].force[j]) - center(b.vertices[i].force[j])) < 1e-9);
}
TEST_CASE("Exact contact probes keep a singleton triangle and reject vertices",
          "[AE-02][UI-D03][UI-D05]") {
    Wing triangle;
    for (auto p : {xyz(0, 0, 0), xyz(0, 1, 0), xyz(1, 0, 0)})
        triangle.points.push_back({{triangle.points.size()}, {0}, 1, p, p});
    const PointId a{0}, b{1}, c{2};
    triangle.faces.push_back(
        {{8},
         Bound{},
         Triangle{
             {99}, {a, b, c}, {triangle.edge(a, b), triangle.edge(b, c), triangle.edge(c, a)}}});
    triangle.stations.push_back({{8}, xyz(.25, .25, 0), xyz(1, 0, 0), xyz(0, 1, 0), {}});
    triangle.prepare();
    const auto answer = solved(triangle.input());
    REQUIRE(answer.edges.size() == 3);
    auto bad = triangle.contact->qualify(InteriorSample{{8}, xyz(0, 0, 0)}, 20);
    REQUIRE_FALSE(bad);
    CHECK(bad.error().first == FacetId{99});
    CHECK(bad.error().failure.code == Code::GeometryInvalid);
    auto point = xyz(0, 0, 0);
    point[2].lo = 0x1p-1074;
    CHECK(triangle.contact->qualify(InteriorSample{{8}, point}, 20));
}
} // namespace
