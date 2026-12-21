#include "aero/topology.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <limits>
#include <type_traits>

namespace uvlas::aero {
namespace {
static_assert(!std::is_convertible_v<PointId, EdgeId>);
static_assert(!std::is_convertible_v<Attached, Material>);

Point point(std::uint64_t id, double x, double y, std::optional<PointId> alias = {}) {
    const Position p{{{x, 0}, {y, 0}, {0, 0}}};
    return {{id}, {71}, 9, p, p, alias};
}

// The shared edge is 2 -> 3. The alias is stored as 30 -> 20, and
// triangle A walks it in reverse. B visits 3 -> 2 in canonical coordinates.
struct Patch {
    std::vector<Point> p{
        point(2, 1, 0), point(3, 1, 1), point(20, 1, 0, PointId{2}), point(30, 1, 1, PointId{3}),
        point(0, 0, 0), point(4, 2, 0)};
    std::vector<Edge> e{{{100}, {2}, {3}},  {{200}, {30}, {20}, EdgeId{100}},
                        {{101}, {30}, {0}}, {{102}, {0}, {20}},
                        {{103}, {2}, {4}},  {{104}, {4}, {3}}};
    std::vector<Face> f{
        {{90},
         Bound{},
         Triangle{{10},
                  {PointId{20}, PointId{30}, PointId{0}},
                  {DirectedEdge{{200}, -1}, DirectedEdge{{101}, 1}, DirectedEdge{{102}, 1}}}},
        {{18},
         Wake{{5}},
         Triangle{{9},
                  {PointId{3}, PointId{2}, PointId{4}},
                  {DirectedEdge{{100}, -1}, DirectedEdge{{103}, 1}, DirectedEdge{{104}, 1}}}}};
    std::vector<DirectedEdge> te{{{100}, 1}};
    auto build() const {
        return Topology::build({p, e, f, te});
    }
};

TEST_CASE("Reverse aliases preserve geometry, induction and Kutta signs", "[AE-02][UW-D03][1.7]") {
    const auto result = Patch{}.build();
    REQUIRE(result);
    const auto& t = **result;
    REQUIRE(t.edge_owners()[1].local_sign == -1);
    REQUIRE(t.facets().size() == 2);
    const auto& a = t.facets()[1];
    const auto& b = t.facets()[0];
    CHECK(a.vertices == std::array{PointId{2}, PointId{3}, PointId{0}});
    CHECK(a.geometry ==
          std::array{DirectedEdge{{100}, 1}, DirectedEdge{{101}, -1}, DirectedEdge{{102}, 1}});
    CHECK(a.induction ==
          std::array{DirectedEdge{{100}, -1}, DirectedEdge{{101}, 1}, DirectedEdge{{102}, -1}});
    CHECK(b.geometry[0] == DirectedEdge{{100}, -1});
    CHECK(b.induction[0] == DirectedEdge{{100}, 1});
    CHECK(std::get<Wake>(b.role).band == BandId{5});
    REQUIRE(t.trailing().size() == 1);
    CHECK(t.trailing()[0].bound_face == FaceId{90});
    CHECK(t.trailing()[0].transfer == 1);
    CHECK(a.induction[0].sign + t.trailing()[0].transfer * b.induction[0].sign == 0);
    CHECK(t.input().edges[1].from == PointId{30});
}

TEST_CASE("Attached and released identities remain distinct across patches and epochs",
          "[AE-05][UW-D04][1.7]") {
    Patch p;
    p.f.pop_back();
    p.te = {{{102}, -1}, {{100}, -1}};
    const auto result = p.build();
    REQUIRE(result);
    const auto& t = **result;
    REQUIRE(t.attached().size() == 3);
    REQUIRE(t.trailing().size() == 2);
    CHECK(t.trailing()[0].transfer == -1);
    CHECK(t.trailing()[1].transfer == -1);
    CHECK(t.trailing()[0].owners == std::array<numeric::Index, 2>{2, 1});
    CHECK(t.trailing()[1].owners == std::array<numeric::Index, 2>{1, 0});
    constexpr auto max = std::numeric_limits<std::uint64_t>::max();
    const auto a = t.release(t.trailing()[0].owners[1], {max});
    const auto b = t.release(t.trailing()[1].owners[0], {max});
    REQUIRE(a);
    REQUIRE(b);
    CHECK(*a == *b);
    CHECK(*a == Material{{2}, {max}});
    CHECK(t.release(1, {0}).value() != *a);
    CHECK(WakePoint{*a} != WakePoint{t.attached()[1]});
    CHECK_FALSE(t.release(-1, {0}));
    CHECK_FALSE(t.release(3, {0}));
    std::reverse(p.te.begin(), p.te.end());
    std::reverse(p.p.begin(), p.p.end());
    std::reverse(p.e.begin(), p.e.end());
    const auto rebuilt = p.build();
    REQUIRE(rebuilt);
    CHECK((*rebuilt)->release(1, {max}).value() == *a);
    CHECK((*rebuilt)->trailing()[1].owners == t.trailing()[1].owners);
    p.p.clear();
    CHECK(t.input().points.size() == 6);
}

TEST_CASE("Bound valence and explicit directed ownership control release", "[AE-06][UW-D07][1.7]") {
    Patch p;
    SECTION("two bound occurrences are an internal seam") {
        p.f[1].role = Bound{};
    }
    SECTION("unknown edge") {
        p.te[0].id = {999};
    }
    SECTION("alias is not a canonical TE") {
        p.te[0].id = {200};
    }
    SECTION("duplicate TE") {
        p.te.push_back(p.te.front());
    }
    SECTION("inconsistent declared wake source") {
        p.te[0].sign = -1;
    }
    SECTION("zero sign") {
        p.te[0].sign = 0;
    }
    SECTION("no incident bound face") {
        p.te[0].id = {104};
    }
    SECTION("two point aliases cannot form a nonzero edge") {
        p.e[2].to = {3};
    }
    SECTION("alias chain") {
        p.p[0].alias_of = PointId{20};
    }
    SECTION("edge alias chain") {
        p.e[0].alias_of = EdgeId{200};
    }
    SECTION("other endpoints") {
        p.e[1].from = {0};
    }
    SECTION("map identity") {
        p.p[2].map = {11};
    }
    SECTION("map version") {
        ++p.p[3].map_version;
    }
    SECTION("reference low word") {
        p.p[3].reference[0].lo = std::numeric_limits<double>::denorm_min();
    }
    SECTION("current low word") {
        p.p[3].current[0].lo = -std::numeric_limits<double>::denorm_min();
    }
    SECTION("edge orientation") {
        std::get<Triangle>(p.f[0].shape).boundary[0].sign = 1;
    }
    SECTION("duplicate facet") {
        std::get<Triangle>(p.f[1].shape).id = {10};
    }
    SECTION("duplicate physical face") {
        p.f[0].id = {18};
    }
    SECTION("duplicate point") {
        p.p[5].id = {3};
    }
    SECTION("unresolved point") {
        p.e[3].to = {42};
    }
    SECTION("duplicate edge") {
        p.e[2].id = {100};
    }
    SECTION("three bound facets sharing an edge") {
        p.f[1].role = Bound{};
        p.p.push_back(point(5, -1, 0));
        p.e.push_back({{105}, {3}, {5}});
        p.e.push_back({{106}, {5}, {2}});
        p.f.push_back(
            {{91},
             Bound{},
             Triangle{{11},
                      {PointId{2}, PointId{3}, PointId{5}},
                      {DirectedEdge{{100}, 1}, DirectedEdge{{105}, 1}, DirectedEdge{{106}, 1}}}});
        p.te.clear();
        REQUIRE(p.build());
        p.te.push_back({{100}, 1});
    }
    CHECK_FALSE(p.build());
}

TEST_CASE("Identity follows explicit bindings, never proximity", "[AE-06][1.7]") {
    Patch p;
    p.p[2].current[0] = {1.5, -.5};
    p.e.push_back({{401}, {2}, {3}});
    const auto result = p.build();
    REQUIRE(result);
    CHECK((*result)->edge_owners().back().id == EdgeId{401});
    CHECK((*result)->input().points[2].current[0].lo == -.5);
    p.p[2].reference[0].lo = std::numeric_limits<double>::infinity();
    const auto invalid = p.build();
    REQUIRE_FALSE(invalid);
    CHECK(invalid.error().code == numeric::Code::Nonfinite);
    REQUIRE(invalid.error().id);
    CHECK(invalid.error().id->value == 20);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = Topology::build({}, stop.get_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == numeric::Code::Cancelled);
    CHECK(Topology::build({}));
}

TEST_CASE("Physical quad uses the prescribed two children and no diagonal shedding",
          "[UW-D01][1.7]") {
    constexpr auto max = std::numeric_limits<std::uint64_t>::max();
    std::array p{point(0, 0, 0), point(1, 0, 1), point(max, 1, 1), point(3, 1, 0)};
    std::array<Edge, 5> e{{{{0}, {0}, {1}},
                           {{1}, {1}, {max}},
                           {{2}, {max}, {3}},
                           {{3}, {3}, {0}},
                           {{4}, {0}, {max}}}};
    const Quad q{
        {FacetId{9}, FacetId{10}},
        {PointId{0}, PointId{1}, PointId{max}, PointId{3}},
        {DirectedEdge{{0}, 1}, DirectedEdge{{1}, 1}, DirectedEdge{{2}, 1}, DirectedEdge{{3}, 1}},
        {{4}, 1}};
    const std::array f{Face{{0}, Bound{}, q}};
    std::array te{DirectedEdge{{2}, 1}};
    const auto result = Topology::build({p, e, f, te});
    REQUIRE(result);
    const auto& t = **result;
    REQUIRE(t.facets().size() == 2);
    CHECK(t.facets()[0].vertices == std::array{PointId{0}, PointId{max}, PointId{1}});
    CHECK(t.facets()[1].vertices == std::array{PointId{0}, PointId{3}, PointId{max}});
    CHECK(t.facets()[0].geometry[0] == DirectedEdge{{4}, 1});
    CHECK(t.facets()[1].geometry[2] == DirectedEdge{{4}, -1});
    REQUIRE(t.release(1, {max}));
    CHECK(*t.release(1, {max}) == Material{{max}, {max}});
    te[0].id = {4};
    CHECK_FALSE(Topology::build({p, e, f, te}));
}
} // namespace
} // namespace uvlas::aero
