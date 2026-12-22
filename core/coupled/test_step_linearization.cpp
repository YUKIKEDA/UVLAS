#include "coupled/advance_j1.hpp"
#include "coupled/initial_j1.hpp"
#include "coupled/test_recovery_trial.hpp"

namespace {
using Parent = j1::TransientParent::Owner;
using W = uvlas::numeric::WordPair;
double total(W x) {
    return x.hi + x.lo;
}
struct TestStep {
    Trial t;
    j1::AdvanceLimits controls{
        {budget.transient, {1ULL << 24, 90, 100}, 1e-8, .2, 5, 6}, 4096, cap, 1};
    explicit TestStep(flow::Transport transport) {
        t.model.growth.transport = transport;
        t.wind = xyz(0, -2, 0);
        controls.solve.endpoint.projection = cap;
    }
    Parent initial(double speed = 0, double rate = 0) const {
        j1::InitialLimits l{controls.solve.endpoint, {4096, 0}, {1, 1, 1, 1, 1, 1}, cap};
        // v_z = rate * x. Both collocation speed and normal wind are
        // rate / 2 at t=0, so the initial circulation is zero.
        auto v = t.zero;
        t.p.mode(v, 0, 2, Q(rate));
        const auto u = t.p.free(v);
        const j1::InitialForcing forcing{
            {{t.id, t.r}, {t.id, u}, {t.id, t.zero}}, xyz(speed, -2, rate / 2), xyz(0, 0, rate)};
        return take(j1::initialize_empty(t.model, forcing, l)).parent;
    }
    j1::StepVariation zero(Parent owner) const {
        const PlateHistory current{t.id, 0, t.u, t.zero, PlateOrigin::Physical};
        const PlateHistory earlier{t.id, -t.model.plate.step, t.u, t.zero, PlateOrigin::Taylor};
        return {owner, current, earlier, {{{0}, {}}}, {}, {{{0}, {}}}, {}, {}, {}};
    }
    j1::AdvanceInput forcing(Parent p) const {
        return {p, {t.id, t.zero}, t.wind, {}};
    }
    j1::StepLinearization apply(const j1::StepVariation& d) const {
        const auto guess = take(j1::predict_transient(t.model, forcing(d.owner), controls));
        const j1::TransientInput x{d.owner,
                                   guess.key,
                                   d.owner->current().time + t.model.plate.step,
                                   {{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}},
                                   guess.positions,
                                   t.wind,
                                   {}};
        return take(j1::apply_step_linearization(t.model, x, d, controls.solve));
    }
    Parent advance(Parent p) const {
        return take(j1::advance_transient(t.model, forcing(p), controls)).recovered.candidate;
    }
};
TEST_CASE("The free material stencil shifts a perturbed parent inflow through birth and BDF2",
          "[J1-D05][J1-D01][UW-D04]") {
    TestStep s(flow::Transport::Free);
    const auto p = s.initial();
    auto d = s.zero(p);
    d.wind = xyz(1, 0, 0);
    const auto a = s.apply(d);
    REQUIRE(a.maximum_scaled <= Q(s.controls.solve.linear_fraction));
    REQUIRE(a.next.initial.empty());
    REQUIRE(a.next.material.size() == 2);
    REQUIRE(std::abs(total(a.next.material.front().position[0]) - .25) < 1e-12);
    REQUIRE(a.next.released.size() == 1);
    REQUIRE(a.next.prior.size() == 1);
    REQUIRE(a.next.earlier.origin == PlateOrigin::Physical);
    REQUIRE(a.next.current.position == s.t.u);
    const auto b = s.apply(a.next);
    REQUIRE(b.next.material.size() == 4);
    REQUIRE(b.next.released.size() == 2);
    REQUIRE(b.next.current.velocity == s.t.zero);
    constexpr double epsilon = 0x1p-10;
    const auto direct = s.advance(s.advance(s.initial(epsilon)));
    for (std::size_t i = 0; i < 4; ++i) {
        const auto& r = b.next.material[i];
        const auto& base = b.next.owner->wake()->rows()[i];
        const auto& moved = direct->wake()->rows()[i];
        REQUIRE(r.id == base.id);
        REQUIRE(r.id == moved.id);
        REQUIRE(std::abs(total(r.position[0]) - (i < 2 ? 1. / 3 : 0)) < 1e-12);
        REQUIRE(std::abs(total(r.previous[0]) - (i < 2 ? .25 : 0)) < 1e-12);
        REQUIRE(std::abs((total(moved.position[0]) - total(base.position[0])) / epsilon -
                         total(r.position[0])) < 1e-11);
    }
    REQUIRE(p->wake()->rows().empty());
    REQUIRE(a.next.owner->wake()->rows().size() == 2);
}
TEST_CASE("Physical PG velocity crosses equilibrium while the released TE keeps the old motion",
          "[J1-D05][J1-D01][UW-D04]") {
    TestStep s(flow::Transport::Prescribed);
    const auto p = s.initial();
    auto d = s.zero(p);
    // h=1/2, displacement x/8 in the span direction at t=0 and
    // velocity -x/4. The displacement reaches zero at the endpoint:
    // no stiffness variation, zero acceleration, no normal motion.
    auto displacement = s.t.zero, earlier = s.t.zero;
    s.t.p.mode(displacement, 0, 0, Q(1, 8));
    s.t.p.mode(earlier, 0, 0, Q(1, 4));
    s.t.p.mode(d.current.velocity, 0, 0, Q(-1, 4));
    d.earlier.velocity = d.current.velocity;
    d.current.position = s.t.p.free(displacement);
    d.earlier.position = s.t.p.free(earlier);
    const auto a = s.apply(d);
    REQUIRE(a.next.current.position == s.t.u);
    REQUIRE(a.next.current.velocity == d.current.velocity);
    REQUIRE(a.next.current.velocity != s.t.zero);
    REQUIRE(a.next.earlier.position == d.current.position);
    REQUIRE(a.action.structure.derivative.balance.acceleration == s.t.zero);
    REQUIRE(a.next.material.size() == 2);
    double maximum = 0;
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& row = a.next.material[i];
        const auto& front = p->wake()->front()[i];
        REQUIRE(row.id.point == front.id.point);
        const double expected = total(front.position[0]) / 8;
        maximum = std::max(maximum, expected);
        REQUIRE(std::abs(total(row.position[0]) - expected) < 1e-12);
        REQUIRE(std::abs(total(row.previous[0]) - expected) < 1e-12);
    }
    REQUIRE(maximum == .125);
}
// Extended Release check: step_linearization "[.step-direct]"
TEST_CASE("A PG step propagates the added mass Taylor stencil and signed circulation",
          "[.step-direct][J1-D05][J1-D03][UW-D03]") {
    TestStep s(flow::Transport::Prescribed);
    const auto p = s.initial();
    auto d = s.zero(p);
    // With initially flat geometry and spanwise velocity gradient,
    // the changing normal is perpendicular to the chordwise flow.
    // This family has an exactly linear added-mass right-hand side.
    const auto unit = s.initial(0, 1);
    d.wind = xyz(0, 0, .5);
    d.current.velocity = unit->current().velocity;
    d.earlier.position = unit->earlier().position;
    for (std::size_t i = 0; i < d.earlier.position.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            d.earlier.position[i][k] -= p->earlier().position[i][k];
    d.earlier.velocity = unit->earlier().velocity;
    d.initial[0] = unit->initial().front();
    const auto a = s.apply(d);
    const double ga = total(a.next.circulation.front().delta);
    REQUIRE(std::abs(center(a.action.flow.rows.front().rate) -
                     (3 * ga - .5 * total(d.initial.front().rate))) < 1e-10);
    const auto b = s.apply(a.next);
    REQUIRE(a.next.current.position != s.t.u);
    REQUIRE(b.next.earlier.position == a.next.current.position);
    REQUIRE(b.next.earlier.velocity == a.next.current.velocity);
    REQUIRE(b.next.material.size() == 4);
    REQUIRE(b.next.released.size() == 2);
    const double gb = total(b.next.circulation.front().delta);
    REQUIRE(std::abs(ga) > 1e-6);
    REQUIRE(total(b.next.prior.front().delta) == ga);
    const auto& te = p->wake()->geometry()->topology().trailing().front();
    REQUIRE(total(b.next.released.back().mu) == te.transfer * ga);
    REQUIRE(std::abs(center(b.action.flow.rows.front().rate) - (3 * gb - 4 * ga)) < 1e-10);
    constexpr double epsilon = 0x1p-14;
    const auto plus = s.advance(s.advance(s.initial(0, epsilon)));
    const auto minus = s.advance(s.advance(s.initial(0, -epsilon)));
    const auto gamma = (total(plus->wake()->circulation().front().gamma) -
                        total(minus->wake()->circulation().front().gamma)) /
                       (2 * epsilon);
    CAPTURE(gamma, gb);
    REQUIRE(std::abs(gamma - gb) < 1e-4);
    auto compare = [&](const PgValues& tangent, const PgValues& high, const PgValues& low) {
        Q error = 0, scale = 0;
        for (std::size_t i = 0; i < tangent.size(); ++i)
            for (unsigned j = 0; j < 3; ++j) {
                const Q v = (high[i][j] - low[i][j]) / (2 * Q(epsilon));
                error = std::max(error, Q(abs(tangent[i][j] - v)));
                scale = std::max(scale, Q(abs(v)));
            }
        CAPTURE(error.convert_to<double>(), scale.convert_to<double>());
        REQUIRE(error < scale / 1000);
    };
    compare(b.next.current.position, plus->current().position, minus->current().position);
    compare(b.next.current.velocity, plus->current().velocity, minus->current().velocity);
}
TEST_CASE("A step tangent refuses stale or incomplete parents and unbalanced endpoints",
          "[J1-D05][N4-08]") {
    TestStep s(flow::Transport::Prescribed);
    const auto parent = s.initial();
    auto d = s.zero(parent);
    auto prediction = take(j1::predict_transient(s.t.model, s.forcing(parent), s.controls));
    auto& t = s.t;
    j1::TransientInput x{parent,
                         prediction.key,
                         Q(1, 2),
                         {{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}},
                         prediction.positions,
                         t.wind,
                         {}};
    auto reject = [&](Code reason, std::stop_token stop = {}) {
        auto r = j1::apply_step_linearization(t.model, x, d, s.controls.solve, stop);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == reason);
        REQUIRE(parent->wake()->epoch().value == 0);
    };
    std::stop_source source;
    source.request_stop();
    reject(Code::Cancelled, source.get_token());
    const auto key = x.key;
    x.key.trial = 0;
    reject(Code::StaleGeneration);
    x.key = key;
    auto& bytes = s.controls.solve.endpoint.plate.integration.bytes;
    const auto original = bytes;
    bytes = 1;
    reject(Code::ResourceExceeded);
    bytes = original;
    d.owner = t.parent;
    reject(Code::StaleGeneration);
    d.owner = parent;
    d.initial.clear();
    reject(Code::InvalidInput);
    d = s.zero(parent);
    d.circulation.front().face.value = 8;
    reject(Code::StaleGeneration);
    d = s.zero(parent);
    prediction.positions.front().position[1].hi -= .125;
    reject(Code::NonlinearUnconverged);
}
} // namespace
