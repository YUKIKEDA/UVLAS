#include "coupled/test_j1_plate.hpp"
#include "coupled/transient_j1.hpp"

namespace {
namespace flow = uvlas::aero::detail;
using Parent = j1::TransientParent::Owner;
constexpr flow::GrowthLimits growth{
    6,
    {100000, 100000},
    {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
const j1::ForceCaps force{Q(1, 100000000), Q(1, 100000000)};
const j1::TransientLimits budget{
    plan,
    {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact},
    {growth, 4, 10000, 1e-12, 10., 1e-15},
    10.,
    force,
    force};
constexpr j1::ParentHistoryLimits blocks{{10000000, cap, cap}, 1000000};
const Position wind = xyz(0, -2, 0);
struct Fixture {
    Plate p = make_plate(Q(1, 8));
    j1::TransientModel m{{p.trial(), 3, Q(1, 2)},
                         {conditions(0).key, 1, 1},
                         {{1}, 42, {.5, 0}, {.5, 0}, flow::Transport::Prescribed},
                         1.25};
    PgTraceId id = p.chart.data().id;
    PgValues zero = PgValues(p.reference.size());
    Parent start() const {
        const auto r = p.free(p.reference), u = p.free(zero);
        const std::array gamma{flow::BoundStrength{{0}, {}}};
        const std::array rates{flow::InitialRate{{0}, {}}};
        return take(j1::start_transient(
            m, {{{id, r}, {id, u}, {id, zero}}, {id, zero}, gamma, rates, wind}, budget));
    }
    // A static first equilibrium followed by a prescribed shear trial.
    // Wake advection is exactly -1 m per interval, for all material ages.
    auto trial(Parent parent, const Q& shear, bool reject = false,
               const Q& extra_velocity = 0) const {
        auto key = parent->grid().key;
        ++key.trial;
        auto position = p.reference, velocity = zero, direction = zero;
        p.mode(position, 0, 2, shear);
        p.mode(velocity, 0, 2, 3 * shear + extra_velocity);
        p.mode(direction, 0, 2, 1);
        const auto r = p.free(position), u = p.free(velocity), dr = p.free(direction),
                   du = p.free(zero);
        std::vector<flow::MaterialPosition> x, dx;
        auto add = [&](uvlas::aero::Material material, Position pt) {
            pt[1].hi -= 1;
            x.push_back({material, pt});
            dx.push_back({material, {}});
        };
        for (const auto& row : parent->wake()->rows())
            add(row.id, row.position);
        for (const auto& node : parent->wake()->front())
            add({node.id.point, parent->wake()->epoch()}, node.position);
        if (reject)
            x.back().id = x.front().id;
        return j1::transient_action(m,
                                    {parent,
                                     key,
                                     parent->current().time + Q(1, 2),
                                     {{id, r}, {id, u}, {id, zero}},
                                     x,
                                     wind,
                                     {}},
                                    {parent, key, {{id, dr}, {id, du}, {id, zero}}, dx, {}, {}},
                                    budget);
    }
    auto save(const j1::TransientAction& a) const {
        return take(j1::save_transient_parent(m, a, budget, blocks));
    }
};
void compare(const j1::TransientAction& a, const j1::TransientAction& b) {
    REQUIRE(a.parent != b.parent);
    REQUIRE(a.candidate->grid().key == b.candidate->grid().key);
    REQUIRE(a.structure.value.kinematic == b.structure.value.kinematic);
    REQUIRE(a.structure.value.balance.original == b.structure.value.balance.original);
    REQUIRE(a.structure.value.balance.support == b.structure.value.balance.support);
    REQUIRE(a.structure.derivative.balance.original == b.structure.derivative.balance.original);
    REQUIRE(a.structure.derivative.balance.support == b.structure.derivative.balance.support);
    REQUIRE(a.aerodynamic.value.force == b.aerodynamic.value.force);
    REQUIRE(a.aerodynamic.derivative.force == b.aerodynamic.derivative.force);
    REQUIRE(a.flow.value.rows[0].equation.circulation == b.flow.value.rows[0].equation.circulation);
    REQUIRE(center(a.flow.value.rows[0].rate) == center(b.flow.value.rows[0].rate));
}
TEST_CASE("A rebuilt J1 parent advances both the first and regular BDF2 stencils after rejection",
          "[pg][J1-D08][IO4-06][UW-D04]") {
    Fixture f;
    const auto first = take(f.trial(f.start(), 0));
    REQUIRE(first.structure.value.balance.original == f.zero);
    const auto state = f.save(first);
    const auto key = first.candidate->grid().key;
    const auto restored = take(j1::restore_transient_parent(f.m, key, {1}, state, budget, blocks));
    REQUIRE(restored->initial().empty());
    REQUIRE(restored->earlier().time == 0);
    REQUIRE(restored->current().time == Q(1, 2));
    REQUIRE(restored->wake()->epoch().value == 1);
    REQUIRE_FALSE(f.trial(restored, 0, true));
    const auto live = take(f.trial(first.candidate, Q(1, 8)));
    const auto replay = take(f.trial(restored, Q(1, 8)));
    compare(live, replay);
    REQUIRE(live.structure.value.kinematic == f.p.free(f.zero));
    REQUIRE(std::abs(live.flow.value.rows[0].equation.circulation) > 1e-5);
    auto second = f.save(replay);
    REQUIRE(second.digest == f.save(live).digest);
    auto again = take(
        j1::restore_transient_parent(f.m, live.candidate->grid().key, {2}, second, budget, blocks));
    second = {};
    REQUIRE(again->current().velocity == live.candidate->current().velocity);
    REQUIRE(again->current().velocity != f.zero);
    REQUIRE(again->earlier().time == Q(1, 2));
    const auto third = take(f.trial(live.candidate, 0));
    const auto retry = take(f.trial(again, 0));
    compare(third, retry);
    REQUIRE(f.save(third).digest == f.save(retry).digest);
}
TEST_CASE("Individually valid but unrelated PG and wake records cannot form a new J1 parent",
          "[pg][J1-D08][IO4-06][UW-D04]") {
    Fixture f;
    auto parent = f.start();
    // Same endpoint geometry and keys. Only the velocity, circulation
    // and their dependent quantities distinguish the two valid records.
    auto a = take(f.trial(parent, 0)), b = take(f.trial(parent, 0, false, Q(1, 8)));
    const auto key = a.candidate->grid().key;
    REQUIRE_FALSE(j1::restore_transient_parent(f.m, key, {1}, {}, budget, blocks));
    const auto first = f.save(a), other = f.save(b);
    REQUIRE(first.plate != other.plate);
    REQUIRE(first.wake != other.wake);
    auto mixed = first;
    mixed.wake = other.wake;
    const auto failure = j1::restore_transient_parent(f.m, key, {1}, mixed, budget, blocks);
    REQUIRE_FALSE(failure);
    REQUIRE(failure.error().code == Code::CheckpointCorrupt);
    mixed.digest = other.digest;
    REQUIRE_FALSE(j1::restore_transient_parent(f.m, key, {1}, mixed, budget, blocks));
    auto changed = key;
    ++changed.trial;
    REQUIRE_FALSE(j1::restore_transient_parent(f.m, changed, {1}, first, budget, blocks));
    REQUIRE_FALSE(j1::restore_transient_parent(f.m, key, {0}, first, budget, blocks));
    REQUIRE_FALSE(j1::restore_transient_parent(f.m, key, {2}, first, budget, blocks));
    auto model = f.m;
    model.air_density += .125;
    REQUIRE_FALSE(j1::restore_transient_parent(model, key, {1}, first, budget, blocks));
    model.air_density = f.m.air_density;
    model.plate.trial.material.young += ldexp(Scalar(1), -150);
    REQUIRE_FALSE(j1::restore_transient_parent(model, key, {1}, first, budget, blocks));
    auto small = blocks;
    small.wake_bytes = first.wake.size() - 1;
    REQUIRE_FALSE(j1::restore_transient_parent(f.m, key, {1}, first, budget, small));
    small = blocks;
    small.plate.payload_bytes = first.plate.size() - 1;
    REQUIRE_FALSE(j1::save_transient_parent(f.m, a, budget, small));
    std::stop_source cancel;
    cancel.request_stop();
    auto stopped =
        j1::restore_transient_parent(f.m, key, {1}, first, budget, blocks, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    a.parent = f.start();
    a.flow.value.parent = a.parent->wake();
    REQUIRE_FALSE(j1::save_transient_parent(f.m, a, budget, blocks));
    a.parent = parent;
    a.flow.value.parent = parent->wake();
    a.candidate = b.candidate;
    REQUIRE_FALSE(j1::save_transient_parent(f.m, a, budget, blocks));
    a.flow.value.candidate = b.candidate->wake();
    REQUIRE_FALSE(j1::save_transient_parent(f.m, a, budget, blocks));
    REQUIRE(j1::restore_transient_parent(f.m, key, {1}, first, budget, blocks));
}
TEST_CASE("A restored free wake remains in equilibrium at the next endpoint",
          "[pg][J1-D08][IO4-06][UW-D04]") {
    Fixture f;
    f.m.growth.transport = flow::Transport::Free;
    const auto first = take(f.trial(f.start(), 0));
    const auto restored = take(j1::restore_transient_parent(f.m, first.candidate->grid().key, {1},
                                                            f.save(first), budget, blocks));
    const auto live = take(f.trial(first.candidate, 0)), replay = take(f.trial(restored, 0));
    compare(live, replay);
    REQUIRE(replay.candidate->wake()->transport_converged());
    REQUIRE(replay.structure.value.balance.original == f.zero);
    REQUIRE(f.save(live).digest == f.save(replay).digest);
}
} // namespace
