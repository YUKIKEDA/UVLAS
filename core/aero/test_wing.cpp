#include "aero/test_wing_support.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>

namespace {
using namespace uvlas::aero::wing_test;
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
        auto fixed = result.rows;
        for (Ord i = 0; i < 8; ++i) {
            const double gamma = data.at("circulation_m2_s").at(i).get<double>();
            const auto& row = result.rows[i];
            fixed[i].circulation = gamma;
            CHECK(std::abs(gamma - row.circulation) < 2.e-10);
            CHECK(std::abs(center(row.residual)) + row.residual.radius < 2.e-10);
        }
        const auto replay = retained_loads(wing.input(1, .001), fixed, limits);
        REQUIRE(replay);
        for (Ord i = 0; i < 3; ++i) {
            const double force = data.at("force_N").at(i).get<double>();
            const double moment = data.at("moment_Nm").at(i).get<double>();
            CHECK(std::abs(center(replay->force[i]) - force) < 1e-11 * 1.2 * 400 * 8.4);
            CHECK(std::abs(center(replay->moment[i]) - moment) <
                  1e-11 * 1.2 * 400 * 8.4 * 1.114285714285714);
            CHECK(std::abs(center(result.force[i]) - force) < 1e-11 * 1.2 * 400 * 8.4);
            CHECK(std::abs(center(result.moment[i]) - moment) <
                  1e-11 * 1.2 * 400 * 8.4 * 1.114285714285714);
        }
    }
}
TEST_CASE("Inherited circulation drives the current edge loads and kinematic transpose without LU",
          "[J1-D03][UW-D05][UW-D06][N4-08]") {
    Wing wing;
    // Split the prescribed wake at 16 m. Equal strengths must cancel
    // the internal spanwise vortex; do not add another trailing edge.
    wing.mesh(2, 4, 5, 16.);
    const auto front = wing.points.size() - 5;
    for (Ord j = 0; j < 5; ++j) {
        auto p = wing.points[front + j];
        p.id = PointId{2000 + j};
        p.current[0].hi += 16;
        p.reference = p.current;
        wing.points.push_back(p);
    }
    for (Ord j = 0; j < 4; ++j) {
        const auto a = wing.points[front + j].id, b = wing.points[front + j + 1].id;
        const auto c = wing.points[front + j + 6].id, d = wing.points[front + j + 5].id;
        const Quad q{{FacetId{2000 + 2 * j}, FacetId{2001 + 2 * j}},
                     {a, b, c, d},
                     {wing.edge(a, b), wing.edge(b, c), wing.edge(c, d), wing.edge(d, a)},
                     wing.edge(a, c)};
        wing.faces.push_back({FaceId{2000 + j}, Wake{{j}}, q});
    }
    wing.prepare(true);
    const auto in = wing.input(3, .001);
    const auto eq = solved(in);
    const auto plan = plan_retained_loads(in);
    REQUIRE(plan);
    auto budget = limits;
    budget.capacity = *plan;
    REQUIRE(budget.capacity.dense_work == 0);
    REQUIRE_FALSE(solve_wing(in, budget));
    const auto loaded = retained_loads(in, eq.rows, budget);
    REQUIRE(loaded);
    REQUIRE(loaded->mapping == in.mapping);
    REQUIRE(loaded->geometry == in.geometry);
    REQUIRE(loaded->usage.dense_work == 0);
    REQUIRE(loaded->usage.queries == eq.rows.size() + eq.edges.size());
    auto same = [](P1Enclosure a, P1Enclosure b) {
        CHECK(a.center.hi == b.center.hi);
        CHECK(a.center.lo == b.center.lo);
        CHECK(a.radius == b.radius);
        CHECK(a.exponent == b.exponent);
    };
    REQUIRE(loaded->edges.size() == eq.edges.size());
    REQUIRE(loaded->vertices.size() == eq.vertices.size());
    REQUIRE(loaded->generalized.size() == 1);
    for (Ord k = 0; k < 3; ++k) {
        same(loaded->force[k], eq.force[k]);
        same(loaded->moment[k], eq.moment[k]);
        for (Ord i = 0; i < eq.edges.size(); ++i) {
            CHECK(loaded->edges[i].edge == eq.edges[i].edge);
            same(loaded->edges[i].force[k], eq.edges[i].force[k]);
        }
        for (Ord i = 0; i < eq.vertices.size(); ++i) {
            CHECK(loaded->vertices[i].point == eq.vertices[i].point);
            same(loaded->vertices[i].force[k], eq.vertices[i].force[k]);
        }
    }
    REQUIRE(eq.generalized.size() == 1);
    same(loaded->generalized.front().force, eq.generalized.front().force);
    Wing single;
    single.mesh(2, 4, 5, 32.);
    single.prepare(true);
    const auto unsplit = solved(single.input(3, .001));
    for (Ord k = 0; k < 3; ++k)
        CHECK(std::abs(center(unsplit.force[k]) - center(loaded->force[k])) < 1e-9);
    same(loaded->power, eq.power);
    same(loaded->explicit_power, eq.explicit_power);

    // Keep the strengths but change the relative wind. The normal residual
    // must survive, and reversing incidence must not reverse the inherited Gamma.
    const auto altered = wing.input(-3, .001);
    const auto moved = retained_loads(altered, eq.rows, budget);
    REQUIRE(moved);
    const auto rows = retained_residual(altered, eq.rows, budget);
    REQUIRE(rows);
    REQUIRE(rows->rows.size() == eq.rows.size());
    REQUIRE(moved->rows.size() == eq.rows.size());
    for (Ord i = 0; i < eq.rows.size(); ++i) {
        CHECK(moved->rows[i].circulation == eq.rows[i].circulation);
        same(moved->rows[i].residual, rows->rows[i].residual);
        CHECK(std::abs(center(moved->rows[i].residual)) > 1.);
    }
    REQUIRE(moved->generalized.size() == 1);
    CHECK(std::abs(center(moved->force[0]) - center(eq.force[0])) > 1.);
    const auto load = center(moved->generalized.front().force);
    CHECK(moved->generalized.front().coordinate.value == 101);
    CHECK(std::abs(load - 2 * center(moved->force[2])) < 1e-9);
    CHECK(std::abs(center(moved->power) - .125 * center(moved->force[0]) - .25 * load) < 1e-9);
    auto reject = [](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
    };
    auto bad = eq.rows;
    std::swap(bad.front(), bad.back());
    reject(retained_loads(in, bad, budget), Code::StaleGeneration);
    bad = eq.rows;
    bad.front().circulation = std::numeric_limits<double>::quiet_NaN();
    reject(retained_loads(in, bad, budget), Code::Nonfinite);
    bad.pop_back();
    reject(retained_loads(in, bad, budget), Code::StaleGeneration);
    std::stop_source source;
    source.request_stop();
    reject(retained_loads(in, eq.rows, budget, source.get_token()), Code::Cancelled);
    budget.capacity.queries = eq.rows.size();
    REQUIRE(retained_residual(in, eq.rows, budget));
    reject(retained_loads(in, eq.rows, budget), Code::ResourceExceeded);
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
