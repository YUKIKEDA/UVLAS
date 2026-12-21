#include "structure/pg_quadrature.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
using Rule = std::vector<PgRuleNode>;
constexpr PgQuadratureLimits budget{1'000'000, 1'000'000'000, 100'000'000, 4096};
constexpr PgReferenceLimits point_budget{10000, 4096};
PgRank rank_for(const Q& sweep = Q(1, 2), const Coefficients& height = {}) {
    const auto d = PgDictionary::make({1, 0, 2, sweep, height},
                                      {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    auto b = PgRank::make(*d, square, {4, 4, 1'000'000'000, 128, 4});
    REQUIRE(b);
    return std::move(*b);
}
PgPartition partition(const PgRank& b, std::uint64_t layer = 12) {
    const PgMesh m{{{0, 0}, {1, 0}, {1, 1}, {0, 1}},
                   {Q(1, 4), Q(1, 2), 1, Q(3, 4)},
                   {{0, 1, 2}, {0, 2, 3}},
                   {{7, -1, -Q(1, 2)}, {layer, -Q(1, 2), 1}},
                   {},
                   {}};
    auto d = PgPartition::make(b, m, {100, 1000, 1000, 10000, 1000000, 4096, 0});
    REQUIRE(d);
    return std::move(*d);
}
PgFrame frame() {
    return {{{{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}}, {0, 0, 0}, 2};
}
Rule first() {
    return {{Q(1, 4), Q(4, 7)}, {Q(5, 6), Q(3, 7)}};
}
Rule other() {
    return {{Q(1, 3), Q(1, 2)}, {Q(2, 3), Q(1, 2)}};
}
Rule mid() {
    return {{Q(1, 2), 1}};
}
Rule endpoints() {
    return {{0, Q(1, 2)}, {1, Q(1, 2)}};
}
Q real(const PgRadical& x) {
    return x.a + x.b;
}
TEST_CASE("Positive PG rules own every layer point in triangle then depth order", "[pg][SH-D07]") {
    const auto b = rank_for();
    const auto p = partition(b);
    auto a = first();
    const auto result = PgQuadrature::make(p, a, other(), other(), budget);
    REQUIRE(result);
    a.clear();
    const auto& records = p.data().volumes;
    const auto& samples = result->data().volumes;
    REQUIRE(result->data().identity == p.data().identity);
    REQUIRE(samples.size() == 8 * records.size());
    REQUIRE(result->data().horizontal.size() == 4 * p.data().horizontal.size());
    REQUIRE(result->data().lateral.size() == 4 * p.data().lateral.size());
    for (std::size_t v = 0; v < records.size(); ++v) {
        Q mass = 0, mapped = 0, u = 0, y = 0, depth = 0;
        for (std::size_t j = 0; j < 8; ++j) {
            const auto& s = samples[8 * v + j];
            REQUIRE(s.volume == v);
            REQUIRE(s.location.u == (j < 4 ? Q(1, 4) : Q(5, 6)));
            REQUIRE(s.location.v == (j < 4 ? Q(1, 4) : Q(1, 18)) * (1 + (j / 2) % 2));
            REQUIRE(s.location.depth == (j % 2 == 0 ? Q(1, 3) : Q(2, 3)));
            REQUIRE(s.weight == (j < 4 ? Q(3, 28) : Q(1, 56)));
            REQUIRE(s.mapped_weight > 0);
            u += s.weight * s.location.u;
            y += s.weight * s.location.v;
            depth += s.weight * s.location.depth;
            mass += s.weight;
            mapped += s.mapped_weight;
        }
        REQUIRE(mass == Q(1, 2));
        REQUIRE(u == Q(1, 6));
        REQUIRE(y == Q(1, 6));
        REQUIRE(depth == Q(1, 4));
        REQUIRE(mapped == (records[v].upper - records[v].lower) / 8);
    }
}
TEST_CASE("Sloping plate has consistent volume, outward areas and separate interface traces",
          "[pg][SH-D07][SH-D02]") {
    const auto b = rank_for();
    const auto p = partition(b);
    const auto q = PgQuadrature::make(p, first(), mid(), mid(), endpoints(), endpoints(), budget);
    REQUIRE(q);
    // X=(H*zeta/2,4s+t,2t), H=(1+s+2t)/4. The determinant is 4H.
    // Its volume is 5, split by widths 1/2 and 3/2 into 5/4 and 15/4.
    std::array<Q, 2> integral{};
    for (std::size_t i = 0; i < q->data().volumes.size(); ++i) {
        const auto r = q->volume(p, b, {0}, frame(), i, point_budget);
        REQUIRE(r);
        REQUIRE(r->point.g == 1);
        const auto& x = r->point.chart;
        REQUIRE(real(r->point.determinant) == 1 + x.s + 2 * x.t);
        REQUIRE(real(r->measure) > 0);
        integral.at(r->point.triangle.layer == 7 ? 0 : 1) += real(r->measure);
    }
    REQUIRE(integral[0] == Q(5, 4));
    REQUIRE(integral[1] == Q(15, 4));
    PgTriple outward{}, internal{};
    Q flux = 0, interface = 0;
    for (const auto kind : {PgFaceKind::Horizontal, PgFaceKind::Lateral}) {
        const bool top = kind == PgFaceKind::Horizontal;
        const auto& list = top ? q->data().horizontal : q->data().lateral;
        for (std::size_t i = 0; i < list.size(); ++i) {
            const auto& sample = list[i];
            const auto r = q->face(p, b, {0}, frame(), kind, i, point_budget);
            REQUIRE(r);
            REQUIRE(r->weight == sample.weight);
            const auto& x = r->point;
            const auto& z = x.zeta;
            PgTriple expected{};
            bool external = true;
            if (top) {
                const auto& face = p.data().horizontal.at(sample.face);
                REQUIRE(face.zeta == z);
                REQUIRE(sample.location.depth == (face.upper ? 1 : 0));
                // All chart triangles have double area 1/4.
                const Q sign = face.upper ? Q(1, 4) : -Q(1, 4);
                expected = {8 * sign, -z * sign / 4, -7 * z * sign / 8};
                external = face.exterior;
                if (!external)
                    interface += abs(real(r->area[0])) * r->weight;
            } else {
                const auto& face = p.data().lateral.at(sample.face);
                const auto& delta = face.delta;
                const Q factor = x.thickness * (x.triangle.upper - x.triangle.lower);
                expected = {0, delta.t * factor, -(4 * delta.s + delta.t) * factor / 2};
                REQUIRE(r->weight == Q(1, 4));
                REQUIRE((sample.location.depth == 0 || sample.location.depth == 1));
            }
            Q squared = 0;
            for (unsigned j = 0; j < 3; ++j) {
                REQUIRE(real(r->area[j]) == expected[j]);
                squared += expected[j] * expected[j];
                if (external) {
                    outward[j] += expected[j] * r->weight;
                    flux += real(x.position[j]) * real(r->area[j]) * r->weight;
                } else
                    internal[j] += expected[j] * r->weight;
            }
            REQUIRE(squared > 0);
            REQUIRE(real(r->squared_norm) == squared);
        }
    }
    REQUIRE(outward == PgTriple{});
    REQUIRE(internal == PgTriple{});
    REQUIRE(interface == 16);
    REQUIRE(flux == 15); // integral of div X = 3 times the physical volume
}
TEST_CASE("PG verifies only required moments and rejects incomplete or invalid interval rules",
          "[pg][SH-D07][N4-02]") {
    const auto b = rank_for();
    const auto p = partition(b);
    const Rule skew{{Q(1, 3), 1}};
    REQUIRE(PgQuadrature::make(p, mid(), skew, skew, budget));
    const auto reject = [&](const Rule& a, const Rule& y, const Rule& z, const Rule& edge,
                            const Rule& depth) {
        const auto r = PgQuadrature::make(p, a, y, z, edge, depth, budget);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::InvalidInput);
    };
    reject({}, mid(), mid(), mid(), mid());
    reject(skew, mid(), mid(), mid(), mid());
    reject(endpoints(), mid(), mid(), mid(), mid());
    reject(mid(), endpoints(), mid(), mid(), mid());
    reject(mid(), mid(), endpoints(), mid(), mid());
    reject(mid(), mid(), mid(), {{-1, 1}}, mid());
    reject(mid(), mid(), mid(), mid(), {{2, 1}});
    reject(mid(), mid(), mid(), mid(), {{0, 0}, {1, 1}});
    reject(mid(), mid(), {{Q(1, 2), Q(1, 3)}}, mid(), mid());
    reject(mid(), {{Q(1, 3), Q(1, 2)}, {Q(1, 3), Q(1, 2)}}, mid(), mid(), mid());
    auto reversed = first();
    std::ranges::reverse(reversed);
    reject(reversed, mid(), mid(), mid(), mid());
    const Q e(1, boost::multiprecision::cpp_int(1) << 140);
    reject({{Q(1, 2) + e, 1}}, mid(), mid(), mid(), mid());
    const Rule narrow{{e, Q(1, 2)}, {1 - e, Q(1, 2)}};
    const auto tiny = PgQuadrature::make(p, narrow, mid(), mid(), budget);
    REQUIRE(tiny);
    REQUIRE(tiny->data().volumes[1].weight == e / 2);
}
TEST_CASE("PG sample budgets precede numerical work and stale owners cannot be combined",
          "[pg][N4-02][N4-08]") {
    const auto b = rank_for();
    const auto p = partition(b);
    const auto rule = mid();
    const auto r = PgQuadrature::make(p, rule, rule, rule, budget);
    REQUIRE(r);
    const auto& d = r->data();
    const auto count = d.volumes.size() + d.horizontal.size() + d.lateral.size();
    const PgQuadratureLimits enough{count, d.bytes, d.actions, 4096};
    REQUIRE(PgQuadrature::make(p, rule, rule, rule, enough));
    for (const auto field : {&PgQuadratureLimits::points, &PgQuadratureLimits::bytes,
                             &PgQuadratureLimits::actions, &PgQuadratureLimits::integer_bits}) {
        auto limit = enough;
        if (field == &PgQuadratureLimits::integer_bits)
            limit.*field = 1;
        else
            --(limit.*field);
        const auto short_call = PgQuadrature::make(p, rule, rule, rule, limit);
        REQUIRE_FALSE(short_call);
        REQUIRE(short_call.error().code == Code::ResourceExceeded);
    }
    auto malformed = rule;
    malformed.front().weight = -1;
    const auto shortage =
        PgQuadrature::make(p, malformed, rule, rule, {count, d.bytes - 1, d.actions, 4096});
    REQUIRE_FALSE(shortage);
    REQUIRE(shortage.error().code == Code::ResourceExceeded);
    const std::stop_source stop;
    stop.request_stop();
    const auto cancelled = PgQuadrature::make(p, rule, rule, rule, budget, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    const auto changed = partition(b, 99);
    const auto stale = r->volume(changed, b, {0}, frame(), 0, point_budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    const auto graph = rank_for(0);
    const auto wrong = r->face(p, graph, {0}, frame(), PgFaceKind::Lateral, 0, point_budget);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::StaleGeneration);
    const auto bad =
        r->face(p, b, {0}, frame(), PgFaceKind::Horizontal, d.horizontal.size(), point_budget);
    REQUIRE_FALSE(bad);
    REQUIRE(bad.error().code == Code::InvalidInput);
    REQUIRE(r->volume(p, b, {0}, frame(), 0, point_budget));
}
TEST_CASE("Oblique PG graph retains the common irrational norm in volume and face measures",
          "[pg][SH-D07][N4-06]") {
    // For f=s+t, the physical normal is (1,-1/2,-3/4)/sqrt(29/16).
    // Projecting a horizontal face on it removes both thickness slopes.
    const auto b = rank_for(Q(1, 2), {{{1, 0}, 1}, {{0, 1}, 1}});
    const auto p = partition(b);
    const auto q = PgQuadrature::make(p, first(), mid(), mid(), budget);
    REQUIRE(q);
    const Q g(29, 16);
    Q volume = 0;
    for (std::size_t i = 0; i < q->data().volumes.size(); ++i) {
        const auto r = q->volume(p, b, {0}, frame(), i, point_budget);
        REQUIRE(r);
        REQUIRE(r->point.g == g);
        REQUIRE(r->measure.a == 0);
        volume += r->measure.b;
    }
    REQUIRE(volume == 5);
    for (const auto kind : {PgFaceKind::Horizontal, PgFaceKind::Lateral}) {
        const bool horizontal = kind == PgFaceKind::Horizontal;
        const auto& samples = horizontal ? q->data().horizontal : q->data().lateral;
        for (std::size_t i = 0; i < samples.size(); ++i) {
            const auto r = q->face(p, b, {0}, frame(), kind, i, point_budget);
            REQUIRE(r);
            const auto& v = r->area;
            const Q expected =
                horizontal ? (p.data().horizontal.at(samples[i].face).upper ? Q(2 * g) : Q(-2 * g))
                           : Q(0);
            REQUIRE(v[0].a - v[1].a / 2 - 3 * v[2].a / 4 == expected);
            REQUIRE(v[0].b - v[1].b / 2 - 3 * v[2].b / 4 == 0);
            Q sum = 0;
            for (const auto& x : v)
                sum += x.a * x.a + g * x.b * x.b;
            REQUIRE(r->squared_norm.a == sum);
            REQUIRE(r->squared_norm.b == 0);
        }
    }
}
} // namespace
