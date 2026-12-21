#include "aero/contact.hpp"

#include <boost/multiprecision/cpp_int.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>

namespace uvlas::aero {
namespace {
using P = std::array<int, 3>;
using Tri = std::array<P, 3>;
using Order = std::array<std::size_t, 3>;
using Q = boost::multiprecision::cpp_rational;
using System = std::array<std::array<Q, 7>, 5>;
constexpr Tri base{{{0, 0, 0}, {4, 0, 0}, {0, 4, 0}}};
constexpr Order order{0, 1, 2};
constexpr ContactLimits ample{100000, 100000};

// An independent barycentric feasibility test. Six nonnegative weights
// satisfy A*x=B*y, sum x=sum y=1. Enumerate independent basic columns,
// eliminate over rationals and look for a feasible common point.
bool feasible(System a, unsigned mask) {
    std::size_t pivot = 0;
    for (unsigned j = 0; j < 6; ++j) {
        if (!(mask & (1u << j)))
            continue;
        auto row = pivot;
        while (row < 5 && a[row][j] == 0)
            ++row;
        if (row == 5)
            return false;
        std::swap(a[row], a[pivot]);
        const Q scale = a[pivot][j];
        for (auto& x : a[pivot])
            x /= scale;
        for (std::size_t r = 0; r < 5; ++r)
            if (r != pivot) {
                const Q factor = a[r][j];
                for (std::size_t k = 0; k < 7; ++k)
                    a[r][k] -= factor * a[pivot][k];
            }
        ++pivot;
    }
    for (std::size_t i = 0; i < 5; ++i)
        if (i < pivot ? a[i][6] < 0 : a[i][6] != 0)
            return false;
    return true;
}
bool intersects(const Tri& a, const Tri& b) {
    System equations{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            equations[i][j] = a[j][i];
            equations[i][3 + j] = -b[j][i];
        }
        equations[3][i] = 1;
        equations[4][3 + i] = 1;
    }
    equations[3][6] = 1;
    equations[4][6] = 1;
    for (unsigned mask = 1; mask < 63; ++mask)
        if (feasible(equations, mask))
            return true;
    return false;
}

struct Mesh {
    std::vector<Point> points;
    std::vector<Edge> edges;
    std::vector<Face> faces;
    PointId vertex(P p) {
        Position xyz{};
        for (std::size_t i = 0; i < 3; ++i)
            xyz[i].hi = p[i];
        const PointId id{points.size()};
        points.push_back({id, {1}, 0, xyz, xyz});
        return id;
    }
    std::array<PointId, 3> vertices(const Tri& p) {
        return {vertex(p[0]), vertex(p[1]), vertex(p[2])};
    }
    void add(std::array<PointId, 3> ids, bool share = false) {
        Triangle t{{faces.size()}, ids, {}};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto a = ids[i], b = ids[(i + 1) % 3];
            const auto known = std::ranges::find_if(edges, [&](const auto& e) {
                return share && std::minmax(a, b) == std::minmax(e.from, e.to);
            });
            if (known != edges.end())
                t.boundary[i] = {known->id, a == known->from ? 1 : -1};
            else {
                const EdgeId id{edges.size()};
                edges.push_back({id, a, b});
                t.boundary[i] = {id, 1};
            }
        }
        faces.push_back({{faces.size()}, faces.empty() ? Role{Bound{}} : Role{Wake{{0}}}, t});
    }
    auto topology() const {
        return Topology::build({points, edges, faces, {}}).value();
    }
    auto check(ContactLimits limits = ample) const {
        return Contact::check(topology(), limits);
    }
};

TEST_CASE("Exact contact agrees with rational feasibility for all vertex orders",
          "[UW-D07][AE-06][1.7]") {
    struct Example {
        Tri other;
        bool touch;
    };
    const std::array cases{Example{base, true},
                           Example{Tri{{{0, 0, 1}, {4, 0, 1}, {0, 4, 1}}}, false},
                           Example{Tri{{{1, 1, 0}, {2, 1, 0}, {1, 2, 0}}}, true},
                           Example{Tri{{{1, 1, -1}, {1, 1, 1}, {3, 3, 0}}}, true},
                           Example{Tri{{{2, 2, 0}, {3, 3, 1}, {4, 4, -1}}}, true},
                           Example{Tri{{{0, 0, 0}, {4, 0, 0}, {2, -1, 0}}}, true},
                           Example{Tri{{{1, -1, 0}, {2, -1, 0}, {2, 5, 0}}}, true},
                           Example{Tri{{{3, 3, 0}, {4, 1, 0}, {4, 4, 0}}}, false},
                           Example{Tri{{{3, 3, -1}, {3, 3, 1}, {4, 1, 0}}}, false},
                           Example{Tri{{{0, 0, 0}, {0, -1, 0}, {-1, 0, 0}}}, true},
                           Example{Tri{{{2, 1, -2}, {2, 1, 3}, {2, 2, 3}}}, true}};
    for (const auto& test : cases) {
        const bool oracle = intersects(base, test.other);
        REQUIRE(oracle == test.touch);
        auto a = order;
        do {
            auto b = order;
            do {
                Mesh mesh;
                const auto x = mesh.vertices(base), y = mesh.vertices(test.other);
                mesh.add({x[a[0]], x[a[1]], x[a[2]]});
                mesh.add({y[b[0]], y[b[1]], y[b[2]]});
                const auto result = mesh.check();
                REQUIRE(result.has_value() == !oracle);
                if (!result) {
                    CHECK(result.error().failure.code == numeric::Code::GeometryInvalid);
                    CHECK(result.error().first == FacetId{0});
                    CHECK(result.error().second == FacetId{1});
                    CHECK(result.error().allowed == Shared::None);
                }
            } while (std::next_permutation(b.begin(), b.end()));
        } while (std::next_permutation(a.begin(), a.end()));
    }
}

TEST_CASE("Oblique cuts use exact rational endpoint order", "[UW-D07][1.7]") {
    const auto transform = [](Tri t) {
        for (auto& p : t) {
            const auto [x, y, z] = p;
            p = {x + y - z, 3 * x - y + z, 2 * y + z};
        }
        return t;
    };
    for (int offset = -3; offset < 6; ++offset) {
        const auto a = transform(base);
        const auto b = transform(Tri{{{offset, -1, -2}, {offset + 3, 1, 1}, {offset + 1, 3, -1}}});
        const bool touch = intersects(a, b);
        for (int exponent : {-900, 0, 900}) {
            Mesh mesh;
            mesh.add(mesh.vertices(a));
            mesh.add(mesh.vertices(b));
            for (auto& p : mesh.points) {
                for (auto& x : p.reference)
                    x.hi = std::ldexp(x.hi, exponent);
                p.current = p.reference;
                p.current[0].hi *= -1;
                p.current[2].hi *= -1;
            }
            const auto checked = mesh.check();
            CHECK(checked.has_value() == !touch);
            if (!checked)
                CHECK(checked.error().failure.code == numeric::Code::GeometryInvalid);
        }
    }
}

TEST_CASE("Failure selection is by facet ID across bound and wake patches", "[UW-D07][1.7]") {
    Mesh mesh;
    mesh.add(mesh.vertices(base));
    mesh.add(mesh.vertices(base));
    mesh.add(mesh.vertices(base));
    std::reverse(mesh.faces.begin(), mesh.faces.end());
    const auto invalid = mesh.check();
    REQUIRE_FALSE(invalid);
    CHECK(invalid.error().first == FacetId{0});
    CHECK(invalid.error().second == FacetId{1});
    const auto missing = Contact::check({}, ample);
    REQUIRE_FALSE(missing);
    CHECK(missing.error().failure.code == numeric::Code::InvalidInput);
}

TEST_CASE("Only the declared common simplex may touch", "[UW-D07][1.7]") {
    Mesh mesh;
    const auto x = mesh.vertices(base);
    mesh.add(x);
    SECTION("shared edge, adjacent surfaces") {
        mesh.add({x[1], x[0], mesh.vertex({1, -1, 0})}, true);
        REQUIRE(mesh.check());
    }
    SECTION("canonical edge and folded neighbor") {
        mesh.add({x[1], x[0], mesh.vertex({1, 0, 1})}, true);
        REQUIRE(mesh.check());
    }
    SECTION("same endpoints, separate edge IDs") {
        mesh.add({x[1], x[0], mesh.vertex({1, -1, 0})});
        const auto r = mesh.check();
        REQUIRE_FALSE(r);
        CHECK(r.error().allowed == Shared::MultipleVertices);
    }
    SECTION("shared edge with excess area") {
        mesh.add({x[1], x[0], mesh.vertex({1, 1, 0})}, true);
        const auto r = mesh.check();
        REQUIRE_FALSE(r);
        CHECK(r.error().allowed == Shared::Edge);
    }
    SECTION("shared vertex only") {
        mesh.add({x[0], mesh.vertex({-1, 0, -1}), mesh.vertex({-1, -1, 1})});
        CHECK(mesh.check());
    }
    SECTION("transverse intersection beyond a shared vertex") {
        mesh.add({x[0], mesh.vertex({1, 1, -1}), mesh.vertex({1, 1, 1})});
        const auto r = mesh.check();
        REQUIRE_FALSE(r);
        CHECK(r.error().allowed == Shared::Vertex);
    }
    SECTION("shared alias") {
        auto alias = mesh.vertex({0, 0, 0});
        mesh.points.back().alias_of = x[0];
        mesh.add({alias, mesh.vertex({-1, -1, 0}), mesh.vertex({0, -1, 0})});
        CHECK(mesh.check());
    }
    SECTION("coincident face with three common edges") {
        mesh.add({x[0], x[2], x[1]}, true);
        CHECK_FALSE(mesh.check());
    }
    SECTION("degenerate in current configuration") {
        mesh.points[2].current[0].hi = 1;
        mesh.points[2].current[1].hi = 0;
        const auto r = mesh.check();
        REQUIRE_FALSE(r);
        CHECK(r.error().configuration == Configuration::Current);
        CHECK_FALSE(r.error().second);
    }
}

TEST_CASE("Low words decide gaps and contacts across scales", "[UW-D07][1.7]") {
    for (int exponent : {-900, 0, 900}) {
        Mesh mesh;
        mesh.add(mesh.vertices(base));
        mesh.add(mesh.vertices(base));
        for (auto& p : mesh.points) {
            for (auto& x : p.reference)
                x.hi = std::ldexp(x.hi, exponent);
            p.reference[2] = {0x1p1000,
                              p.id.value < 3 ? 0. : std::numeric_limits<double>::denorm_min()};
            p.current = p.reference;
        }
        const auto separated = mesh.check({24, 0});
        REQUIRE(separated);
        CHECK((*separated)->reference().candidates == 0);
        for (auto& p : mesh.points)
            p.current[2].lo = 0;
        const auto touch = mesh.check({24, 1});
        REQUIRE_FALSE(touch);
        CHECK(touch.error().configuration == Configuration::Current);
        CHECK(touch.error().failure.code == numeric::Code::GeometryInvalid);
    }
}

TEST_CASE("Two children of a quad are checked after refit", "[UW-D07][1.7]") {
    Mesh mesh;
    for (auto p : std::array<P, 4>{{{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 0}}})
        mesh.vertex(p);
    mesh.edges = {
        {{0}, {0}, {1}}, {{1}, {1}, {2}}, {{2}, {2}, {3}}, {{3}, {3}, {0}}, {{4}, {0}, {2}}};
    const Quad quad{
        {FacetId{0}, FacetId{1}},
        {PointId{0}, PointId{1}, PointId{2}, PointId{3}},
        {DirectedEdge{{0}, 1}, DirectedEdge{{1}, 1}, DirectedEdge{{2}, 1}, DirectedEdge{{3}, 1}},
        {{4}, 1}};
    mesh.faces.push_back({{0}, Bound{}, quad});
    REQUIRE(mesh.check({24, 2}));
    mesh.points[3].current[0].hi = .25;
    mesh.points[3].current[1].hi = .75;
    const auto result = mesh.check({24, 2});
    REQUIRE_FALSE(result);
    CHECK(result.error().allowed == Shared::Edge);
    CHECK(result.error().configuration == Configuration::Current);
}

TEST_CASE("Closed BVH enumeration agrees with exhaustive boxes and charges both passes",
          "[UW-D07][1.7]") {
    Mesh mesh;
    for (int k = 0; k < 7; ++k) {
        const int a = k * 10;
        mesh.add(mesh.vertices(Tri{{{a, 0, 0}, {a + 2, 0, 0}, {a, 2, 0}}}));
        mesh.add(mesh.vertices(Tri{{{a + 3, 3, 0}, {a + 3, 1, 0}, {a + 1, 3, 0}}}));
        for (int j = 0; j < 3; ++j)
            mesh.points[mesh.points.size() - 1 - static_cast<std::size_t>(j)].current[0].hi +=
                (k % 2 == 0 ? 4. : 0.);
    }
    const auto count = [&](auto member) {
        std::size_t pairs = 0;
        for (std::size_t i = 0; i < mesh.faces.size(); ++i)
            for (std::size_t j = 0; j < i; ++j) {
                bool overlap = true;
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto range = [&](std::size_t f) {
                        std::array<double, 3> values{};
                        for (std::size_t n = 0; n < 3; ++n)
                            values[n] = (mesh.points[3 * f + n].*member)[k].hi;
                        return std::ranges::minmax(values);
                    };
                    auto a = range(i), b = range(j);
                    overlap &= a.max >= b.min && b.max >= a.min;
                }
                if (overlap)
                    ++pairs;
            }
        return pairs;
    };
    const auto ref = count(&Point::reference), now = count(&Point::current);
    REQUIRE(ref == 7);
    REQUIRE(now == 3);
    const auto nodes = 2 * mesh.faces.size() - 1;
    const auto visits = 2 * nodes * (nodes + 1);
    const auto r = mesh.check({visits, ref + now});
    REQUIRE(r);
    CHECK((*r)->reference().candidates == ref);
    CHECK((*r)->current().candidates == now);
    CHECK((*r)->current().check_visits == (*r)->current().count_visits);
    const auto too_few_visits = mesh.check({visits - 1, ref + now});
    const auto too_few_pairs = mesh.check({visits, ref + now - 1});
    REQUIRE_FALSE(too_few_visits);
    REQUIRE_FALSE(too_few_pairs);
    CHECK(too_few_visits.error().failure.code == numeric::Code::ResourceExceeded);
    CHECK(too_few_pairs.error().failure.code == numeric::Code::ResourceExceeded);
    CHECK(too_few_pairs.error().configuration == Configuration::Current);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = Contact::check(mesh.topology(), ample, stop.get_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().failure.code == numeric::Code::Cancelled);
    CHECK(Mesh{}.check({0, 0}));
}
} // namespace
} // namespace uvlas::aero
