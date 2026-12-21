#pragma once
#include "coupled/recovery_j1.hpp"
#include "coupled/test_j1_plate.hpp"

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
} // namespace
