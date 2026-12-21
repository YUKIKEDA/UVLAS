#include "structure/pg_plate_integration.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <chrono>
namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
constexpr PlateRuleSpec main_rule{36, 9}, check_rule{37, 10};
using Clock = std::chrono::steady_clock;
Q power(const Q& x, unsigned n) {
    Q v = 1;
    for (unsigned i = 0; i < n; ++i)
        v *= x;
    return v;
}
Q direct(const PlateRule& r, unsigned i, unsigned j, unsigned k) {
    Q first = 0, second = 0, third = 0;
    for (const auto& x : r.first.nodes)
        first += x.weight * power(x.x, i) * power(1 - x.x, j + 1);
    for (const auto& x : r.second.nodes)
        second += x.weight * power(x.x, j);
    for (const auto& x : r.thickness.nodes)
        third += x.weight * power(2 * x.x - 1, k);
    return first * second * third;
}
// For X -> X*(1+a*zeta^2), integrate the squared Green norm over
// 0<=X<=1, thickness h. With nu=0 this is W/(E/2).
Q energy(const Q& z, const Q& a, const Q& h) {
    const Q f = 1 + a * z * z;
    const Q xx = (f * f - 1) / 2;
    const Q shear = 2 * a * z * f / h;
    const Q zz = 8 * a * a * z * z / (h * h);
    return xx * xx + 2 * shear * shear / 3 + zz * zz / 5;
}
Q integral(const PlateRule& r, const Q& a, const Q& h) {
    Q total = 0;
    for (const auto& x : r.thickness.nodes)
        total += x.weight * energy(2 * x.x - 1, a, h);
    return total;
}
TEST_CASE("PG primary and independent positive rules integrate the actual plate envelope",
          "[pg][SH-D04][N4-04][FD-10]") {
    const Q h(1, 8);
    const auto p = make_plate(h);
    const auto start = Clock::now();
    const auto checked =
        take(PlateIntegration::prepare(p.trial(), main_rule, check_rule, 256, plan, cap));
    const auto elapsed = std::chrono::duration<double>(Clock::now() - start).count();
    const auto& d = checked.proof();
    CAPTURE(elapsed, d.bytes, d.actions);
    REQUIRE(d.chart == p.chart.data().id);
    REQUIRE(d.partition == p.p.data().identity);
    REQUIRE(d.volumes.size() == 8);
    REQUIRE(d.lateral.size() == 8);
    REQUIRE(d.surface == 36);
    REQUIRE(d.depth == 8);
    REQUIRE(d.primary.volume_points == 101232);
    REQUIRE(d.independent.volume_points == 118560);
    REQUIRE(d.primary.lateral_points == 8 * 37 * 9);
    REQUIRE(d.independent.lateral_points == 8 * 38 * 10);
    REQUIRE(d.primary_error == 0);
    REQUIRE(d.independent_error == 0);
    REQUIRE(d.rule_difference == 0);
    REQUIRE(d.continuous_cell.size() == 703);
    REQUIRE(d.continuous_depth.size() == 9);
    const Q a(1, 20);
    const Q a2 = a * a, a3 = a2 * a, a4 = a3 * a, h2 = h * h;
    const Q oracle = a2 / 5 + a3 / 7 + a4 / 36 + 8 * (a2 / 3 + 2 * a3 / 5 + a4 / 7) / (3 * h2) +
                     64 * a4 / (25 * h2 * h2);
    REQUIRE((energy(-1, a, h) + 4 * energy(0, a, h) + energy(1, a, h)) / 6 != oracle);
    for (const auto* r : {&d.primary, &d.independent}) {
        for (const auto* axis : {&r->first, &r->second, &r->thickness}) {
            Q last = 0, total = 0;
            for (const auto& node : axis->nodes) {
                REQUIRE(node.x > last);
                REQUIRE(node.x < 1);
                REQUIRE(node.weight > 0);
                total += node.weight;
                last = node.x;
            }
            REQUIRE(total == 1);
        }
        REQUIRE(integral(*r, a, h) == oracle);
        Q expected(1, 9);
        for (unsigned i = 1; i <= 38; ++i) {
            if (i <= 17)
                expected *= i;
            if (i <= 19)
                expected *= i;
            expected /= i;
        }
        REQUIRE(direct(*r, 17, 19, 8) == expected);
        REQUIRE(direct(*r, 1, 0, 7) == 0);
        REQUIRE(r->cell.size() == 4 * 703);
        for (unsigned i = 0; i <= 36; ++i)
            for (unsigned j = 0; i + j <= 36; ++j) {
                const Q value = (i % 2 || j % 2) ? Q(0) : Q(1, (i + 1) * (j + 1));
                for (unsigned c = 0; c < 4; ++c)
                    REQUIRE(r->cell[c * 703 + (i + j) * (i + j + 1) / 2 + j] == value);
            }
    }
    auto state = p.reference;
    p.mode(state, 0, 0, Q(1, 4));
    p.mode(state, 3, 0, Q(1, 10));
    p.mode(state, 19, 2, Q(1, 10));
    const auto free = p.free(state);
    const auto id = d.chart;
    const auto result = take(checked.stiffness().assemble({id, free}, cap));
    const PgValues v(free.size());
    const auto continuous = take(plate_action(p.trial(), {id, free}, {id, v}, {}, plan));
    REQUIRE(abs(result.energy - continuous.energy) <= result.energy_error);
    REQUIRE(result.energy_error > 0);
    for (unsigned i = 0; i < result.order; ++i)
        REQUIRE(abs(result.scale * result.force[i] -
                    continuous.residual.dual.free_force[i / 3][i % 3]) <= result.force_error);
}
TEST_CASE("PG quadrature refuses insufficient degrees and incomplete proofs",
          "[pg][SH-D04][N4-08][FD-10]") {
    const auto p = make_plate(Q(1, 8));
    const auto check = [&](PlateRuleSpec a, PlateRuleSpec b, Code code, PgTraceLimits budget = cap,
                           const std::stop_token& stop = {}) {
        const auto result = PlateIntegration::prepare(p.trial(), a, b, 192, plan, budget, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    check(main_rule, main_rule, Code::InvalidInput);
    check(main_rule, {37, 9}, Code::InvalidInput);
    check({7, 9}, check_rule, Code::PrecisionUnresolved);
    check({36, 3}, check_rule, Code::PrecisionUnresolved);
    check({36, 8}, check_rule, Code::PrecisionUnresolved);
    // Reject insufficient degree before spending any stiffness budget.
    auto empty = plan;
    empty.integration.bytes = 0;
    const auto early = PlateIntegration::prepare(p.trial(), {36, 8}, check_rule, 192, empty, cap);
    REQUIRE_FALSE(early);
    REQUIRE(early.error().code == Code::PrecisionUnresolved);
    for (auto item : {&PgTraceLimits::bytes, &PgTraceLimits::actions, &PgTraceLimits::integer_bits,
                      &PgTraceLimits::rows, &PgTraceLimits::nonzeros}) {
        auto budget = cap;
        budget.*item = 1;
        check(main_rule, check_rule, Code::ResourceExceeded, budget);
    }
    std::stop_source cancel; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    cancel.request_stop();
    check(main_rule, check_rule, Code::Cancelled, cap, cancel.get_token());
}
TEST_CASE("PG cell means are invariant to a nonuniform thickness triangulation",
          "[pg][SH-D04][FD-10]") {
    const auto p = make_plate(Q(1, 8), true);
    const auto integrated =
        take(PlateIntegration::prepare(p.trial(), main_rule, {38, 11}, 192, plan, cap));
    const auto& proof = integrated.proof();
    REQUIRE(proof.volumes.size() > 8);
    REQUIRE(proof.independent.volume_points == proof.volumes.size() * 40 * 39 * 11);
    for (std::size_t i = 0; i < proof.primary.cell.size(); ++i) {
        REQUIRE(proof.primary.cell[i] == proof.independent.cell[i]);
        REQUIRE(proof.primary.cell[i] == proof.continuous_cell[i % 703]);
    }
}
} // namespace
