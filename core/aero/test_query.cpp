#include "aero/query.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::WordPair;
constexpr P1Accuracy accuracy{P1Precision::TwoWord, 1e-28, 1e-28};
Position xy(double x, double y) {
    return {{{x, 0}, {y, 0}, {0, 0}}};
}
Point point(std::uint64_t id, double x, double y) {
    const auto p = xy(x, y);
    return {{id}, {0}, 0, p, p};
}
Contact::Owner quad() {
    auto alias = point(4, 1, 1);
    alias.alias_of = PointId{2};
    alias.current[0] = {1.25, -.25};
    const std::array p{point(0, 0, 0), point(1, 0, 1), point(2, 1, 1),
                       point(3, 1, 0), alias,          point(5, 0, 0)};
    const std::array<Edge, 7> e{{{{0}, {0}, {1}},
                                 {{1}, {1}, {2}},
                                 {{2}, {2}, {3}},
                                 {{3}, {3}, {0}},
                                 {{4}, {0}, {2}},
                                 {{5}, {4}, {0}, EdgeId{4}},
                                 {{6}, {0}, {2}}}};
    const Quad q{
        {FacetId{9}, FacetId{10}},
        {PointId{0}, PointId{1}, PointId{2}, PointId{3}},
        {DirectedEdge{{0}, 1}, DirectedEdge{{1}, 1}, DirectedEdge{{2}, 1}, DirectedEdge{{3}, 1}},
        {{4}, 1}};
    const std::array faces{Face{{1}, Bound{}, q}};
    const auto mesh = Topology::build({p, e, faces, {}});
    REQUIRE(mesh);
    const auto checked = Contact::check(*mesh, {64, 64});
    REQUIRE(checked);
    return *checked;
}
void rejected(const P1Query& q, Code code) {
    auto answer = evaluate_p1(q, accuracy);
    REQUIRE_FALSE(answer);
    REQUIRE(answer.error().code == code);
}
TEST_CASE("Quad query aliases, endpoints and child edges require canonical support",
          "[AE-03][UI-D03][UI-D05]") {
    auto owner = quad();
    struct Example {
        Source source;
        Support expected;
    };
    const std::array examples{Example{SourceVertex{{4}}, PointId{2}},
                              Example{SourceEdge{{5}, {.25, 0}}, EdgeId{4}},
                              Example{SourceEdge{{5}, {0, 0}}, PointId{0}},
                              Example{SourceEdge{{4}, {1, 0}}, PointId{2}},
                              Example{SourceFace{{9}, {.25, 0}, {0, 0}}, EdgeId{4}},
                              Example{SourceFace{{10}, {0, 0}, {.5, 0}}, EdgeId{4}},
                              Example{SourceFace{{9}, {1, 0}, {0, 0}}, PointId{2}},
                              Example{SourceFace{{10}, {0, 0}, {0, 0}}, PointId{0}}};
    for (auto child : {FacetId{9}, FacetId{10}})
        for (const auto& item : examples) {
            const P1Query q{owner, {99}, item.source, child, {.125, 0}};
            auto answer = evaluate_p1(q, accuracy);
            REQUIRE(answer);
            REQUIRE(answer->support == item.expected);
            REQUIRE(answer->incidence == Incidence::Verified);
            REQUIRE(answer->source.snapshot == owner);
            REQUIRE(answer->source.id == QueryId{99});
            auto ideal = q;
            ideal.radius = {1, -1};
            rejected(ideal, Code::GeometryInvalid);
        }
    // The interior of the first child is detached from the second, despite
    // both facets belonging to the same physical face.
    P1Query q{owner, {1}, SourceFace{{9}, {.25, 0}, {.25, 0}}, {10}, {0, 0}};
    auto exterior = evaluate_p1(q, accuracy);
    REQUIRE(exterior);
    REQUIRE(exterior->incidence == Incidence::Detached);
    REQUIRE(exterior->support == Support{FacetId{9}});
    q.target = {9};
    rejected(q, Code::GeometryInvalid);
    q.radius = {.125, 0};
    auto inside = evaluate_p1(q, accuracy);
    REQUIRE(inside);
    REQUIRE(inside->incidence == Incidence::Verified);
    q.snapshot.reset();
    owner.reset();
    rejected(q, Code::InvalidInput);
    REQUIRE(inside->source.snapshot->topology().facets().size() == 2);
}
TEST_CASE("Geometric agreement alone cannot confer incidence", "[AE-03][UI-D05]") {
    auto owner = quad();
    const std::array<Source, 5> impostors{FreePoint{xy(0, 0)}, FreePoint{xy(.25, .25)},
                                          FreePoint{xy(.25, .5)}, SourceVertex{{5}},
                                          SourceEdge{{6}, {.25, 0}}};
    for (const auto& source : impostors)
        for (double eps : {0., .125})
            rejected({owner, {1}, source, {9}, {eps, 0}}, Code::GeometryInvalid);
    auto outside = xy(.5, .5);
    outside[0].lo = 0x1p-50;
    auto answer = evaluate_p1({owner, {1}, FreePoint{outside}, {9}, {.125, 0}}, accuracy);
    REQUIRE(answer);
    REQUIRE(answer->incidence == Incidence::Detached);
    outside[0].lo = -0x1p-50;
    rejected({owner, {1}, FreePoint{outside}, {9}, {.125, 0}}, Code::GeometryInvalid);
    const std::array<Source, 7> invalid{SourceVertex{{42}},
                                        SourceEdge{{42}, {.5, 0}},
                                        SourceFace{{42}, {0, 0}, {0, 0}},
                                        SourceEdge{{4}, {1, 0x1p-100}},
                                        SourceEdge{{4}, {0, -0x1p-100}},
                                        SourceFace{{9}, {.5, 0}, {.5, 0x1p-100}},
                                        SourceFace{{9}, {.5, 0}, {0, -0x1p-100}}};
    for (const auto& source : invalid)
        rejected({owner, {1}, source, {9}, {1, 0}}, Code::InvalidInput);
    rejected({owner, {1}, FreePoint{xy(0, 0)}, {42}, {1, 0}}, Code::InvalidInput);
    rejected({owner,
              {1},
              SourceFace{{9}, {.5, std::numeric_limits<double>::infinity()}, {0, 0}},
              {9},
              {1, 0}},
             Code::Nonfinite);
}
TEST_CASE(
    "Rational material expression preserves the third coefficient and all vertex permutations",
    "[AE-03][UI-D03][UI-D04]") {
    using R = boost::multiprecision::cpp_rational;
    using I = boost::multiprecision::cpp_int;
    auto word = [](WordPair p) -> R { return R(p.hi) + R(p.lo); };
    std::array<Point, 3> points{point(0, 1, 2), point(1, 4, -1), point(2, 2, 6)};
    for (auto& p : points) {
        p.current[0].lo = 0x1p-120;
        p.current[1].lo = 0x1p-150;
    }
    std::array<std::size_t, 3> order{0, 1, 2};
    do {
        std::array<Edge, 3> edges{};
        Triangle triangle{{0}, {}, {}};
        for (std::size_t i = 0; i < 3; ++i) {
            edges[i] = {{i}, {order[i]}, {order[(i + 1) % 3]}};
            triangle.vertices[i] = {order[i]};
            triangle.boundary[i] = {{i}, 1};
        }
        const std::array f{Face{{1}, Bound{}, triangle}};
        auto mesh = Topology::build({points, edges, f, {}});
        REQUIRE(mesh);
        auto owner = Contact::check(*mesh, {4, 4});
        REQUIRE(owner);
        const WordPair u{.25, 0x1p-80}, v{.125, 0x1p-190};
        const std::array<R, 3> weights{1 - word(u) - word(v), word(u), word(v)};
        const P1Query q{*owner, {99}, SourceFace{{0}, u, v}, {0}, {.25, 0}};
        const auto resolved = p1::resolve(q, {});
        for (std::size_t a = 0; a < 3; ++a) {
            R expected = 0;
            for (std::size_t i = 0; i < 3; ++i)
                expected += weights[i] * word(points[order[i]].current[a]);
            REQUIRE(R(I(resolved.point[a]), I(1) << 2148) == expected);
        }
        auto result = evaluate_p1(q, accuracy);
        REQUIRE(result);
        REQUIRE(result->support == Support{FacetId{0}});
        REQUIRE(result->incidence == Incidence::Verified);
    } while (std::next_permutation(order.begin(), order.end()));
    const auto edge = p1::resolve({quad(), {0}, SourceEdge{{5}, {.25, 0}}, {9}, {1, 0}}, {});
    REQUIRE(R(I(edge.point[0]), I(1) << 2148) == R(1, 4));
}
} // namespace
