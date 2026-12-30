#include "structure/pg_laminate.hpp"

#include <catch2/catch_test_macros.hpp>

#include <utility>
namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using Q = Rational;
using S = Scalar;
using uvlas::numeric::Code;
constexpr LaminateLimits limits{{2'000'000'000, 8192}, 100'000'000, {10'000'000, 10'000'000}};

constexpr double stretch = 1.125;
struct Panel {
    PgTransform transform;
    PgPartition partition;
    std::vector<Vec> x, dx;
    std::array<Layer, 2> layers{};
    [[nodiscard]] auto run(const PgQuadrature& rule, LaminateLimits bound = limits,
                           const std::stop_token& stop = {}) const {
        const PgFrame frame{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, 1};
        return integrate_laminate(transform, frame, partition, rule, layers, {x, dx}, bound, stop);
    }
};
std::pair<PgRank, PgPartition> partitioned(const Q& h) {
    const auto d = PgDictionary::make({1, 0, 1, 0, {{{2, 0}, Q(1, 8)}}},
                                      {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    const uvlas::numeric::Array<PgPoint> triangle{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}};
    auto rank = PgRank::make(*d, triangle, {16, 1000, 1'000'000'000, 128, 4});
    REQUIRE(rank);
    const PgMesh mesh{triangle, {h, 2 * h, h}, {{0, 1, 2}}, {{9, -1, Q(1, 4)}, {4, Q(1, 4), 1}}, {},
                      {}};
    auto p = PgPartition::make(*rank, mesh, {100, 1000, 1000, 10000, 1000000, 4096, 0});
    REQUIRE(p);
    REQUIRE(p->data().volumes.size() == 2);
    return {std::move(*rank), std::move(*p)};
}
std::pair<std::vector<Vec>, std::vector<Vec>> stretched(const PgTransform& t) {
    const auto n = t.basis().basis.size();
    std::vector<Vec> x(n), dx(n);
    for (const unsigned k : {0U, 1U, 2U, 27U, 28U, 29U, 31U}) {
        const auto w = t.required(k);
        REQUIRE(w);
        for (const auto& e : *w) {
            const S weight = e.weight.convert_to<S>();
            if (k == 31)
                dx[e.column][1] += weight;
            else if (k % 3 == 0) {
                x[e.column][0] += stretch * weight;
                dx[e.column][0] += weight;
            } else
                x[e.column][k % 3] += weight;
        }
    }
    return {std::move(x), std::move(dx)};
}
Panel panel(const Q& h = Q(1, 16)) {
    auto [rank, p] = partitioned(h);
    const auto n = rank.data().basis.size();
    // A known non-diagonal change of scale, not a physical Gram certificate.
    std::vector<PgBound> gram(n * (n + 1) / 2);
    for (std::size_t i = 0; i < n; ++i)
        gram[i * (i + 1) / 2 + i] = {4, 4};
    gram[1] = {2, 2};
    gram[2] = {5, 5};
    auto t =
        PgTransform::generate(std::move(rank), gram, 0, 80, 80, {1'000'000'000, 1'000'000'000});
    REQUIRE(t);
    auto [x, dx] = stretched(*t);
    const Tensor axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    // Material order is deliberately independent of depth.
    std::array<Layer, 2> layers{
        {{4, 5, Orthotropic{{24, 18, 16}, {}, {3, 4, 5}}, axes, {-S(1) / 32}},
         {9, 2, Isotropic{12, 0}, axes, {S(1) / 16}}}};
    return {std::move(*t), std::move(p), std::move(x), std::move(dx), std::move(layers)};
}
struct Rules {
    const std::array<PgRuleNode, 1> mid{PgRuleNode{Q(1, 2), 1}};
    // Positive symmetric Gauss data on [0,1] rounded to 18 decimal places.
    const Q scale = 1'000'000'000'000'000'000LL;
    const Q a = Q(33765242898423986LL) / scale, b = Q(169395306766867743LL) / scale,
            c = Q(380690406958401546LL) / scale;
    const Q wa = Q(85662246189585173LL) / scale, wb = Q(180380786524069304LL) / scale,
            wc = Q(1, 2) - wa - wb;
    const std::array<PgRuleNode, 6> gauss{
        {{a, wa}, {b, wb}, {c, wc}, {1 - c, wc}, {1 - b, wb}, {1 - a, wa}}};
    const Q depth = Q(211324865405187118LL) / scale;
    const std::array<PgRuleNode, 2> pair_rule{{{depth, Q(1, 2)}, {1 - depth, Q(1, 2)}}};
};
PgQuadrature rule(const PgPartition& p, PgRule a, PgRule z) {
    // In this triangle s=u/2. The projected observables below are constant
    // in t and their densities, including det J, are linear in zeta.
    const std::array mid{PgRuleNode{Q(1, 2), 1}};
    auto r = PgQuadrature::make(p, a, mid, z, {1'000'000, 100'000'000, 1'000'000, 8192});
    REQUIRE(r);
    return std::move(*r);
}
// The surface z=s^2/8 is a cylinder. Its single nonzero curvature is
// (1/4)/(1+s^2/16)^(3/2). Integrate the width (1/2-s) and both parallel
// offsets directly. |s^2/16|<=1/64 bounds both series tails below 1e-70.
S volume(const S& low, const S& high) {
    const auto moment = [](unsigned j) -> S { return 1 / (pow(S(2), j + 2) * (j + 1) * (j + 2)); };
    S sum = 0, root = 1, inv = 1;
    for (unsigned i = 0; i < 40; ++i) {
        const S m = moment(2 * i), n = moment(2 * i + 1), o = moment(2 * i + 2);
        sum += root * (high - low) * (m + 2 * n) / 32 -
               inv * (high * high - low * low) * (m + 4 * n + 4 * o) / 8192;
        root *= (S(1) / 2 - i) / (16 * (i + 1));
        inv /= -16;
    }
    return sum;
}
using Observations = std::array<S, 4>;
Observations reference() {
    Observations v{};
    for (const bool top : {false, true}) {
        const S volume0 = top ? volume(S(1) / 4, 1) : volume(-1, S(1) / 4);
        const S e = (stretch * stretch - 1) / 2 + (top ? S(1) / 32 : -S(1) / 16);
        const S modulus = top ? 24 : 12;
        v[0] += volume0 * modulus * e * e / 2;
        v[1] += volume0 * modulus * stretch * e;
        v[2] += volume0 * modulus * (stretch * stretch + e);
        v[3] += volume0 * (top ? 5 : 2);
    }
    return v;
}
Observations observe(std::span<const Vec> dx, const Action& result) {
    Observations v{result.energy};
    for (std::size_t i = 0; i < dx.size(); ++i) {
        v[1] += dx[i][0] * result.force[i][0];
        v[2] += dx[i][0] * result.tangent[i][0];
        v[3] += dx[i][1] * result.mass[i][1];
    }
    return v;
}
TEST_CASE("A cut parabolic cylinder preserves through-thickness stress and laminate work",
          "[pg][SH-D04][SH-D07][MAT-D04][MAT-D05][MAT-D06]") {
    const auto m = panel();
    const Rules rules;
    const auto coarse = m.run(rule(m.partition, rules.mid, rules.mid));
    const auto fine = m.run(rule(m.partition, rules.gauss, rules.pair_rule));
    REQUIRE(coarse);
    REQUIRE(fine);
    REQUIRE(fine->stress.size() == 24);
    for (std::size_t i = 0; i < fine->stress.size(); ++i) {
        const bool top = i >= 12;
        const auto& s = fine->stress[i];
        REQUIRE(s.layer == (top ? 4 : 9));
        const S elastic = top ? S(21) / 128 : S(9) / 128;
        const S modulus = top ? 24 : 12;
        const S stress = modulus * elastic;
        REQUIRE(abs(s.elastic[0] - elastic) < S("1e-65"));
        for (unsigned j = 0; j < 3; ++j)
            for (unsigned k = 0; k < 3; ++k) {
                const S axial = (j == 0 && k == 0) ? 1 : 0;
                REQUIRE(abs(s.deformation[j][k] - ((j == k ? 1 : 0) + axial / 8)) < S("1e-65"));
                REQUIRE(abs(s.second_piola[j][k] - axial * stress) < S("1e-65"));
                REQUIRE(abs(s.first_piola[j][k] - axial * stretch * stress) < S("1e-65"));
                REQUIRE(abs(s.cauchy[j][k] - axial * stretch * stress) < S("1e-65"));
                REQUIRE(abs(s.delta_piola[j][k] - axial * (stress + stretch * stretch * modulus)) <
                        S("1e-65"));
            }
    }
    const auto expected = reference(), lo = observe(m.dx, *coarse), hi = observe(m.dx, *fine);
    for (unsigned i = 0; i < 4; ++i) {
        CAPTURE(i, expected[i], lo[i], hi[i]);
        REQUIRE(abs(lo[i] - expected[i]) > S("1e-6"));
        REQUIRE(abs(hi[i] - expected[i]) < S("1e-14"));
    }
}
TEST_CASE("Normal extension changes the stress between two depths within each curved ply",
          "[pg][SH-D02][SH-D04][SH-D07][MAT-D04][MAT-D05]") {
    auto m = panel();
    const S gamma = S(5) / 4;
    for (auto& v : m.x)
        v[0] /= stretch;
    for (const unsigned k : {27U, 28U, 29U}) {
        const auto normal = m.transform.required(k);
        REQUIRE(normal);
        for (const auto& e : *normal)
            m.x[e.column][k % 3] += (gamma - 1) * e.weight.convert_to<S>();
    }
    for (auto& layer : m.layers) {
        layer.law = Isotropic{layer.id == 9 ? 12 : 24, 0};
        layer.initial[1] = layer.initial[2] = layer.initial[0];
    }
    const Rules rules;
    const auto result = m.run(rule(m.partition, rules.mid, rules.pair_rule));
    REQUIRE(result);
    REQUIRE(result->stress.size() == 4);
    // s=1/4: slope 1/16, thickness 3/32. The tangential stretch is the
    // ratio of parallel-curve arc lengths at distances gamma*d and d.
    const S slope = S(1) / 16, g = 1 + slope * slope, curvature = 1 / (4 * g * sqrt(g));
    const Vec tangent{1 / sqrt(g), 0, slope / sqrt(g)};
    const Vec normal{-tangent[2], 0, tangent[0]};
    for (unsigned i = 0; i < 4; ++i) {
        const auto& s = result->stress[i];
        const bool top = i >= 2;
        const S fraction = (i % 2 == 0 ? rules.depth : 1 - rules.depth).convert_to<S>();
        const S zeta = top ? (1 + 3 * fraction) / 4 : -1 + 5 * fraction / 4;
        const S offset = curvature * zeta * 3 / 64;
        const S alpha = (1 - gamma * offset) / (1 - offset);
        const S initial = top ? -S(1) / 32 : S(1) / 16;
        const S modulus = top ? 24 : 12;
        for (unsigned j = 0; j < 3; ++j)
            for (unsigned k = 0; k < 3; ++k) {
                const S stress = modulus * ((alpha * alpha - 1) * tangent[j] * tangent[k] / 2 +
                                            (gamma * gamma - 1) * normal[j] * normal[k] / 2 -
                                            (j == k ? initial : S(0)));
                REQUIRE(abs(s.second_piola[j][k] - stress) < S("1e-65"));
            }
    }
}
TEST_CASE("A laminate action cannot mix thickness generations or return a partial layer",
          "[pg][SH-D07][N4-02][N4-08]") {
    auto m = panel();
    const Rules rules;
    const auto r = rule(m.partition, rules.mid, rules.mid);
    const auto reject = [](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    std::stop_source stop; // NOLINT(misc-const-correctness): request_stop on MSVC
    stop.request_stop();
    reject(m.run(r, limits, stop.get_token()), Code::Cancelled);
    auto bound = limits;
    bound.material.visits = (2 + 4 * m.x.size() + 2) * 2 - 1;
    reject(m.run(r, bound), Code::ResourceExceeded);
    ++bound.material.visits;
    REQUIRE(m.run(r, bound));
    bound = limits;
    bound.material.bytes = sizeof(Stress);
    reject(m.run(r, bound), Code::ResourceExceeded);
    bound = limits;
    bound.sample_bytes = 1;
    reject(m.run(r, bound), Code::ResourceExceeded);
    bound = limits;
    bound.reference.visits = 1;
    reject(m.run(r, bound), Code::ResourceExceeded);
    reject(panel(Q(1, 32)).run(r), Code::StaleGeneration);
    m.layers[0].id = 8;
    reject(m.run(r), Code::InvalidInput);
    m.layers[0].id = 4;
    for (auto& row : m.x)
        row[0] *= -1;
    reject(m.run(r), Code::GeometryInvalid);
}

ConditionedLaminate physical_panel() {
    auto [rank, p] = partitioned(Q(1, 16));
    PgFrame frame{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, 1};
    const auto midpoint = [](unsigned count) {
        std::vector<PgRuleNode> nodes;
        nodes.reserve(count);
        for (unsigned i = 0; i < count; ++i)
            nodes.push_back({Q(2 * i + 1, 2 * count), Q(1, count)});
        return nodes;
    };
    const auto a = midpoint(12), z = midpoint(2);
    auto q = PgQuadrature::make(p, a, a, z, {1'000'000, 1'000'000'000, 100'000'000, 4096});
    REQUIRE(q);
    constexpr PgTransformLimits plan{400'000'000, 100'000'000'000};
    const auto prepare = [&](PgTransformLimits budget) {
        return LaminateGram::prepare(std::move(rank), std::move(frame), std::move(p), std::move(*q),
                                     {288, 256, {2'000'000'000, 8192}, budget});
    };
    const auto short_plan = prepare({});
    REQUIRE_FALSE(short_plan);
    REQUIRE(short_plan.error().code == Code::ResourceExceeded);
    auto g = prepare(plan);
    REQUIRE(g);
    const auto short_transform = std::move(*g).condition(320, 224, {});
    REQUIRE_FALSE(short_transform);
    REQUIRE(short_transform.error().code == Code::ResourceExceeded);
    auto t = std::move(*g).condition(320, 224, plan);
    REQUIRE(t);
    return std::move(*t);
}
// In the synthetic basis T0^{-1} has diagonal 2 and just one off-diagonal
// (0,1)=1. Recover the dual on the common raw basis, then compare every
// component in the physical basis with T^T times that independent dual.
void compare_dual(const PgTransform& t, std::span<const Vec> synthetic,
                  std::span<const Vec> physical) {
    REQUIRE(synthetic.size() == physical.size());
    const S denominator = pow(S(2), t.bits());
    for (std::size_t j = 0; j < physical.size(); ++j) {
        Vec expected{};
        for (std::size_t i = 0; i <= j; ++i) {
            const S unit = t.units()[j * (j + 1) / 2 + i].convert_to<S>() / denominator;
            for (unsigned k = 0; k < 3; ++k) {
                expected[k] += unit * (2 * synthetic[i][k] + (i == 1 ? synthetic[0][k] : S(0)));
            }
        }
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(abs(expected[k] - physical[j][k]) < S("1e-54"));
    }
}
TEST_CASE("A physical PG Gram transform preserves the full curved laminate action",
          "[pg][SH-D03][SH-D04][SH-D07][MAT-D05]") {
    const auto physical = physical_panel();
    const auto& t = physical.transform();
    REQUIRE(t.basis().basis.size() == 74);
    const auto [x, dx] = stretched(t);
    REQUIRE(physical.gram_rule().data().volumes.size() == 576);
    // Unit translation norm is the discrete volume. Integrate both plies
    // together so the odd offset term cancels; use the twelve s strips only.
    S discrete = 0, norm = 0;
    for (unsigned i = 0; i < 12; ++i) {
        const S s = S(2 * i + 1) / 48;
        discrete += (S(1) / 2 - s) * (1 + 2 * s) * sqrt(1 + s * s / 16) / (16 * 24);
    }
    for (const auto& v : dx)
        norm += v[1] * v[1];
    REQUIRE(abs(norm - discrete) < S("1e-20"));
    const Rules rules;
    const auto m = panel();
    const auto q = rule(physical.partition(), rules.gauss, rules.pair_rule);
    const auto target = m.run(q);
    const auto result = physical.integrate(q, m.layers, {x, dx}, limits);
    REQUIRE(target);
    REQUIRE(result);
    REQUIRE(result->stress.size() == 24);
    for (std::size_t i = 0; i < result->stress.size(); ++i) {
        const auto& s = result->stress[i];
        REQUIRE(s.layer == (i < 12 ? 9 : 4));
        REQUIRE(abs(s.first_piola[0][0] - stretch * (i < 12 ? 12 * 9 : 24 * 21) / 128) <
                S("1e-65"));
    }
    const auto expected = reference(), actual = observe(dx, *result);
    for (unsigned i = 0; i < 4; ++i)
        REQUIRE(abs(actual[i] - expected[i]) < S("1e-14"));
    compare_dual(t, target->force, result->force);
    compare_dual(t, target->tangent, result->tangent);
    compare_dual(t, target->mass, result->mass);
}
} // namespace
