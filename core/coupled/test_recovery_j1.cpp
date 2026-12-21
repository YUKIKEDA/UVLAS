#include "coupled/recovery_j1.hpp"
#include "coupled/test_j1_plate.hpp"

#include <string_view>

namespace {
namespace flow = uvlas::aero::detail;
const j1::RecoveryLimits budget{
    {plan,
     {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact},
     {{6,
       {100000, 100000},
       {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
       1e-18,
       1e-18,
       1e-18,
       1e-12,
       1e-12},
      4,
      10000,
      1e-12,
      10.,
      1e-15},
     10.,
     {Q(1, 100000000), Q(1, 100000000)},
     {Q(1, 100000000), Q(1, 100000000)}},
    4096,
    cap,
    1,
    1,
    100};
const Plate& plate() {
    static const auto p = make_plate(Q(1, 8));
    return p;
}
struct Trial {
    const Plate& p = plate();
    PgTraceId id = p.chart.data().id;
    PgValues zero = PgValues(p.reference.size()), r = p.free(p.reference), u = p.free(zero),
             f = zero, dr = p.free(zero);
    uvlas::coupled::transfer::Key key = conditions(0).key;
    j1::TransientModel model{{p.trial(), 3, Q(1, 2)},
                             {key, 1, 1},
                             {{key.model}, 42, {.5, 0}, {.5, 0}, flow::Transport::Prescribed},
                             1.25};
    j1::TransientParent::Owner parent;
    std::vector<flow::MaterialPosition> x, dx;
    Position wind = xyz(0, -2, .125);
    Trial() {
        const std::array gamma{flow::BoundStrength{{0}, {}}};
        const std::array rates{flow::InitialRate{{0}, {}}};
        parent = take(j1::start_transient(
            model, {{{id, r}, {id, u}, {id, zero}}, {id, zero}, gamma, rates, xyz(0, -2, 0)},
            budget.transient));
        ++key.trial;
        for (const auto& v : parent->wake()->front()) {
            const uvlas::aero::Material material{v.id.point, {0}};
            auto position = v.position;
            position[1].hi -= 1;
            position[2].hi += .03125;
            x.push_back({material, position});
            dx.push_back({material, {}});
        }
    }
    j1::TransientInput input() const {
        return {parent, key, parent->current().time + Q(1, 2), {{id, r}, {id, u}, {id, f}}, x,
                wind,   {}};
    }
    j1::TransientAction run() const {
        return take(j1::transient_action(
            model, input(), {parent, key, {{id, dr}, {id, dr}, {id, zero}}, dx, {}, {}},
            budget.transient));
    }
};
TEST_CASE("Recovery balances the actual nonzero rate load and original reactions",
          "[J1-D01][J1-D02][J1-D08][SH-D03]") {
    Trial t;
    const auto& p = t.p;
    // J1 first Taylor stencil, h=1/2. Velocity z=s/16, so D_h v=3s/16.
    auto v = t.zero;
    p.mode(v, 0, 2, Q(1, 16));
    t.u = p.free(v);
    const auto first = t.run();
    REQUIRE(first.candidate->wake()->transport_converged());
    const auto gamma = first.flow.value.rows.front().equation.circulation;
    REQUIRE(std::abs(gamma) > 1e-4);
    REQUIRE(std::abs(center(first.flow.value.rows.front().rate) - 3 * gamma) < 1e-14);
    REQUIRE(first.aerodynamic.value.force != t.zero);
    // Manufacture net M*(s/4) + C^T lambda with undeformed plate.
    auto expected = t.zero, discrete = t.zero;
    p.mode(expected, 0, 2, Q(1, 4));
    p.mode(discrete, 0, 2, Q(3, 16));
    t.f = take(plate_mass(p.trial(), 3, {t.id, expected}, cap));
    Q work = 0;
    for (std::size_t i = 0; i < t.f.size(); ++i)
        work += expected[i][2] * t.f[i][2];
    REQUIRE(work == Q(1, 128)); // density * thickness * integral (s/4)^2
    const auto& g = p.chart.equations().data();
    PgValues lambda(g.original.size()), support = t.zero;
    const auto row = p.chart.data().pivots.front().original;
    lambda[row] = {1, -2, 3};
    for (const auto& term : g.entries(row))
        for (unsigned k = 0; k < 3; ++k)
            support[term.column][k] -= term.weight * lambda[row][k];
    for (std::size_t i = 0; i < t.f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            t.f[i][k] -= first.aerodynamic.value.force[i][k] + support[i][k];
    const auto a = t.run();
    auto allowed = budget;
    Q gap = 0;
    for (const auto& r : v)
        if (abs(r[2]) > gap)
            gap = abs(r[2]);
    allowed.acceleration_gap = gap;
    const auto out = take(j1::recover_endpoint(t.model, t.input(), a, allowed));
    REQUIRE(out.candidate == a.candidate);
    REQUIRE(out.rows.size() == 1);
    REQUIRE(center(out.rows.front().rate) == center(first.flow.value.rows.front().rate));
    REQUIRE(out.force_width == a.aerodynamic.value.width);
    REQUIRE(out.a_bal == expected);
    REQUIRE(out.dh_v == discrete);
    REQUIRE(out.difference == v);
    REQUIRE(out.lambda_bal == lambda);
    REQUIRE(out.support == support);
    REQUIRE(out.support != a.structure.value.balance.support);
    for (std::size_t i = 0; i < t.f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(out.total_force[i][k] == t.f[i][k] + first.aerodynamic.value.force[i][k]);
    for (auto* bound : {&allowed.acceleration_gap, &allowed.force, &allowed.kinematic}) {
        *bound = 0;
        auto bad = j1::recover_endpoint(t.model, t.input(), a, allowed);
        REQUIRE_FALSE(bad);
        REQUIRE(bad.error().code == Code::NonlinearUnconverged);
        allowed = budget;
    }
    REQUIRE(t.parent->wake()->epoch().value == 0);
}
TEST_CASE("Recovery retains three accepted material steps with BDF2 circulation",
          "[J1-D01][J1-D02][J1-D08]") {
    Trial t;
    auto strict = budget;
    strict.kinematic = 0;
    strict.acceleration_gap = 0;
    strict.force = Q(1, 100000000);
    double prev = 0, old = 0;
    for (unsigned step = 1; step <= 3; ++step) {
        if (step != 1) {
            ++t.key.trial;
            t.x.clear();
            t.dx.clear();
            t.wind = xyz(0, -2, step == 2 ? .25 : .1875);
            // h=1/2. The two previous increments of the oldest row are
            // 1/32 and 3/32. Both old rows increment by 3/32 at step 3.
            auto add = [&](uvlas::aero::Material id, Position pos, double dz) {
                pos[1].hi -= 1;
                pos[2].hi += dz;
                t.x.push_back({id, pos});
                t.dx.push_back({id, {}});
            };
            for (const auto& row : t.parent->wake()->rows())
                add(row.id, row.position, .09375);
            for (const auto& node : t.parent->wake()->front())
                add({node.id.point, t.parent->wake()->epoch()}, node.position,
                    step == 2 ? .09375 : .109375);
        }
        const auto first = t.run();
        for (std::size_t i = 0; i < t.f.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                t.f[i][k] = -first.aerodynamic.value.force[i][k];
        const auto a = t.run();
        const auto out = take(j1::recover_endpoint(t.model, t.input(), a, strict));
        REQUIRE(out.a_bal == t.zero);
        REQUIRE(out.dh_v == t.zero);
        REQUIRE(out.support == t.zero);
        REQUIRE(out.total_force == t.zero);
        const auto next = out.rows.front().equation.circulation;
        REQUIRE(std::abs(center(out.rows.front().rate) - (3 * next - 4 * old + prev)) < 1e-14);
        REQUIRE(std::abs(center(out.rows.front().rate) - 2 * (next - old)) > 1e-5);
        REQUIRE(out.candidate->wake()->epoch().value == step);
        prev = old;
        old = next;
        t.parent = out.candidate;
    }
}
TEST_CASE("Recovery rejects stale actions and failed transport without publication",
          "[J1-D08][N4-08]") {
    Trial t;
    auto a = t.run();
    const auto check = [&](Code code) {
        auto result = j1::recover_endpoint(t.model, t.input(), a, budget);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
        if (code == Code::NonlinearUnconverged)
            REQUIRE(std::string_view(result.error().operation.data()) == "j1.recovery.transport");
    };
    auto small = budget;
    small.work.actions = 0;
    REQUIRE_FALSE(j1::recover_endpoint(t.model, t.input(), a, small));
    std::stop_source source;
    source.request_stop();
    REQUIRE_FALSE(j1::recover_endpoint(t.model, t.input(), a, budget, source.get_token()));
    ++t.key.trial;
    check(Code::StaleGeneration);
    --t.key.trial;
    auto& row = a.flow.value.rows.front();
    const auto saved = row;
    row.rate = {};
    check(Code::StaleGeneration);
    row = saved;
    row.equation.residual = {{1, 0}, 0, 0};
    check(Code::LinearUnconverged);
    row = saved;
    a.aerodynamic.value.force.front()[1] += 1;
    check(Code::StaleGeneration);
    a.aerodynamic.value.force.front()[1] -= 1;
    a.structure.value.balance.acceleration.front()[2] += 1;
    check(Code::StaleGeneration);
    a.structure.value.balance.acceleration.front()[2] -= 1;
    a.reduced_width.front()[0] += 1;
    check(Code::StaleGeneration);
    a.reduced_width.front()[0] -= 1;
    t.f.front()[2] += 1;
    check(Code::StaleGeneration);
    t.x.front().position[1].hi -= .03125;
    check(Code::StaleGeneration);
    a = t.run();
    check(Code::NonlinearUnconverged);
    REQUIRE(t.parent->wake()->rows().empty());
}
} // namespace
