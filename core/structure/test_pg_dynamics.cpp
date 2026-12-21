#include "structure/pg_dynamics.hpp"
#include "structure/pg_test_cantilever.hpp"

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
const Q depth(1, 8), rho(17, 3), dt(1, 10);
const Plate& specimen() {
    static const auto p = make_plate(depth);
    return p;
}
PgValues axial(const Plate& p, const Q& x) {
    PgValues y(p.reference.size());
    p.mode(y, 0, 0, x);
    return y;
}
PgValues position(const Plate& p, const Q& offset) {
    auto q = p.reference;
    p.mode(q, 0, 0, offset);
    return p.free(q);
}
Q dot(const PgValues& x, const PgValues& y) {
    REQUIRE(x.size() == y.size());
    Q r = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            r += x[i][k] * y[i][k];
    return r;
}
// The sum of the unconditioned bilinear hats is 1. Back substitution
// obtains a Cartesian mode z^2/2 without using any computed Gram entry.
PgValues quadratic(const Plate& p) {
    const auto& b = p.t.basis();
    PgValues v(b.basis.size());
    using Z = boost::multiprecision::cpp_int;
    const Z den = Z(1) << p.t.bits();
    const auto t = [&](std::size_t i, std::size_t j) {
        return Q(Z(p.t.units()[j * (j + 1) / 2 + i]), den);
    };
    unsigned hats = 0;
    for (auto i = v.size(); i-- > 0;) {
        const auto j = b.selected.at(i);
        if (j >= 33 && b.source.at(j - 33).kind == PgKind::Quadratic) {
            v[i][0] = 1;
            ++hats;
        }
        for (auto k = i + 1; k < v.size(); ++k)
            v[i][0] -= t(i, k) * v[k][0];
        v[i][0] /= t(i, i);
    }
    REQUIRE(hats == b.quadratic_rank);
    return v;
}
TEST_CASE("Consistent inertia integrates the through thickness polynomial and Cartesian work",
          "[pg][SH-D03][J1-D01]") {
    const auto& p = specimen();
    const auto id = p.chart.data().id;
    const auto apply = [&](const PgValues& x) {
        return take(plate_mass(p.trial(), rho, {id, x}, cap));
    };
    const Q m = depth * rho;
    PgValues translation(p.reference.size()), normal(p.reference.size());
    p.mode(translation, 30, 0);
    p.mode(normal, 29, 0);
    const auto z2 = quadratic(p);
    const auto z2mass = apply(z2);
    REQUIRE(dot(translation, z2mass) == m * depth * depth / 24);
    REQUIRE(dot(z2, z2mass) == m * depth * depth * depth * depth / 320);
    REQUIRE(dot(normal, z2mass) == 0);
    REQUIRE(dot(z2, apply(translation)) == dot(translation, z2mass));
    const auto cartesian = apply(p.reference);
    REQUIRE(dot(p.reference, cartesian) == m * (Q(2, 3) + depth * depth / 12));
    REQUIRE(dot(translation, cartesian) == m / 2);
    REQUIRE(dot(normal, cartesian) == 0);
    auto cap_small = cap;
    cap_small.bytes = 1;
    const auto limited = plate_mass(p.trial(), rho, {id, z2}, cap_small);
    REQUIRE_FALSE(limited);
    REQUIRE(limited.error().code == Code::ResourceExceeded);
    REQUIRE_FALSE(plate_mass(p.trial(), 0, {id, z2}, cap));
}
PgValues combine(PgValues a, const PgValues& b, const Q& scale) {
    REQUIRE(a.size() == b.size());
    for (std::size_t i = 0; i < a.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            a[i][k] += scale * b[i][k];
    return a;
}
TEST_CASE("Taylor startup verifies the original force and supports before first BDF2",
          "[pg][J1-D01][J1-D03][N4-04]") {
    const auto& p = specimen();
    const DynamicPlate model{p.trial(), rho, dt};
    const auto id = p.chart.data().id;
    const auto r = position(p, 0), v = axial(p, 1), u = p.free(v), a = axial(p, 2);
    auto force = take(plate_mass(p.trial(), rho, {id, a}, cap));
    const auto row = p.chart.data().pivots.front().original;
    PgValues reaction(a.size());
    for (const auto& x : p.chart.equations().data().entries(row))
        reaction[x.column][2] = 7 * x.weight;
    force = combine(force, reaction, -1);
    const PlateEndpoint initial{{id, r}, {id, u}, {id, force}};
    const auto start = take(plate_start(model, 0, initial, {id, a}, plan));
    REQUIRE(start.initial.time == 0);
    REQUIRE(start.initial.velocity == v);
    REQUIRE(start.initial.origin == PlateOrigin::Physical);
    REQUIRE(start.auxiliary.origin == PlateOrigin::Taylor);
    REQUIRE(start.auxiliary.time == -dt);
    REQUIRE(start.auxiliary.position == position(p, -dt));
    REQUIRE(start.auxiliary.velocity == axial(p, 1 - 2 * dt));
    REQUIRE(start.position == p.reference);
    REQUIRE(start.balance.original == reaction);
    REQUIRE(start.balance.support == reaction);
    PgValues expected(p.chart.equations().data().original.size());
    expected[row][2] = 7;
    REQUIRE(start.balance.dual.lambda == expected);
    const auto wrong = plate_start(model, 0, initial, {id, v}, plan);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::LinearUnconverged);
    REQUIRE_FALSE(plate_start(model, 0, initial, {id, p.reference}, plan));

    const Q stretch = Q(17, 150);
    const auto r1 = position(p, stretch), u1 = p.free(axial(p, Q(6, 5)));
    const PlateEndpoint current{{id, r1}, {id, u1}, {id, force}};
    const PlateEndpoint direction{{id, u}, {id, u}, {id, reaction}};
    const auto result =
        take(plate_bdf2(model, dt, current, direction, {start.initial, start.auxiliary}, {}, plan));
    REQUIRE(result.value.kinematic == PgValues(r.size()));
    REQUIRE(result.value.balance.acceleration == a);
    const Q F = 1 + stretch, E = (F * F - 1) / 2;
    REQUIRE(dot(u, result.value.balance.dual.free_force) == depth * 12 * E * F);
    REQUIRE(result.derivative.kinematic == p.free(axial(p, 14)));
    REQUIRE(result.derivative.balance.acceleration == axial(p, 15));
    REQUIRE(dot(u, result.derivative.balance.dual.free_force) ==
            depth * (12 * (F * F + E) + 5 * rho));
    REQUIRE(result.value.endpoint.origin == PlateOrigin::Physical);
    REQUIRE(result.value.endpoint.time == dt);
}
// Five-point differentiation is exact over the rationals for the cubic
// StVK residual along this affine perturbation (including both parents).
PgValues slope(const PgValues& minus2, const PgValues& minus1, const PgValues& plus1,
               const PgValues& plus2) {
    const auto diff = combine(combine(minus2, plus2, -1), combine(plus1, minus1, -1), 8);
    return combine(PgValues(diff.size()), diff, Q(64, 12));
}
TEST_CASE("Real BDF2 histories and original reactions participate in the full tangent",
          "[pg][J1-D01][J1-D02][J1-D05]") {
    const auto& p = specimen();
    const DynamicPlate model{p.trial(), rho, dt};
    const auto id = p.chart.data().id;
    const auto delta = p.free(axial(p, 2)), du = p.free(axial(p, -1)), load = axial(p, 3);
    const PlateEndpoint direction{{id, delta}, {id, du}, {id, load}};
    const PlateHistory dn{id, dt, p.free(axial(p, 4)), axial(p, 5), PlateOrigin::Physical};
    const PlateHistory dm{id, 0, p.free(axial(p, 1)), axial(p, -3), PlateOrigin::Physical};
    const auto run = [&](const Q& s) {
        const auto r = position(p, Q(1, 8) + 2 * s), u = p.free(axial(p, 1 - s)),
                   f = axial(p, 2 + 3 * s);
        const PlateEndpoint current{{id, r}, {id, u}, {id, f}};
        const PlateHistory n{id, dt, position(p, Q(1, 12) + 4 * s), axial(p, 2 + 5 * s),
                             PlateOrigin::Physical};
        const PlateHistory m{id, 0, position(p, s), axial(p, 3 - 3 * s), PlateOrigin::Physical};
        return take(
            plate_bdf2(model, 2 * dt, current, direction, {n, m}, PlateStencil{dn, dm}, plan));
    };
    const auto exact = run(0);
    REQUIRE(exact.value.balance.acceleration == axial(p, -10));
    const auto& d = exact.derivative;
    REQUIRE(d.endpoint.velocity == axial(p, -1));
    REQUIRE(d.balance.acceleration == axial(p, -130));
    REQUIRE(d.kinematic == p.free(axial(p, -44)));
    const auto m2 = run(-Q(1, 32)).value, m1 = run(-Q(1, 64)).value;
    const auto p1 = run(Q(1, 64)).value, p2 = run(Q(1, 32)).value;
    const auto verify = [&](auto read) {
        REQUIRE(read(d) == slope(read(m2), read(m1), read(p1), read(p2)));
    };
    verify([](const DynamicAction& x) -> const auto& { return x.position; });
    verify([](const DynamicAction& x) -> const auto& { return x.balance.original; });
    verify([](const DynamicAction& x) -> const auto& { return x.balance.dual.free_force; });
    verify([](const DynamicAction& x) -> const auto& { return x.balance.dual.lambda; });
    verify([](const DynamicAction& x) -> const auto& { return x.balance.support; });
}
TEST_CASE("Rejected PG stencils leave physical history available for a deterministic retry",
          "[pg][J1-D08][N4-08]") {
    const auto& p = specimen();
    const DynamicPlate model{p.trial(), rho, dt};
    const auto id = p.chart.data().id;
    const auto r = position(p, 0), zero = axial(p, 0), u = p.free(zero);
    const PlateEndpoint current{{id, r}, {id, u}, {id, zero}};
    const PlateEndpoint direction{{id, u}, {id, u}, {id, zero}};
    const PlateHistory n{id, dt, r, zero, PlateOrigin::Physical};
    const PlateHistory m{id, 0, r, zero, PlateOrigin::Physical};
    const auto run = [&](const PlateHistory& x, const PlateHistory& y, std::stop_token stop = {}) {
        return plate_bdf2(model, 2 * dt, current, direction, {x, y}, {}, plan, stop);
    };
    auto bad = m;
    bad.velocity = p.reference;
    REQUIRE_FALSE(run(n, bad));
    bad = m;
    bad.position.pop_back();
    REQUIRE_FALSE(run(n, bad));
    bad = m;
    bad.id[0] ^= 1;
    const auto stale = run(n, bad);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    bad = n;
    bad.origin = PlateOrigin::Taylor;
    REQUIRE_FALSE(run(bad, m));
    REQUIRE_FALSE(run(m, n));
    bad = m;
    bad.time = -dt;
    REQUIRE_FALSE(run(n, bad));
    bad = m;
    bad.origin = PlateOrigin::Taylor;
    REQUIRE_FALSE(
        plate_bdf2(model, 2 * dt, current, direction, {n, m}, PlateStencil{n, bad}, plan));
    auto stale_load = direction;
    stale_load.load.id[3] ^= 4;
    const auto invalid = plate_bdf2(model, 2 * dt, current, stale_load, {n, m}, {}, plan);
    REQUIRE_FALSE(invalid);
    REQUIRE(invalid.error().code == Code::StaleGeneration);
    const DynamicPlate stopped_time{p.trial(), rho, 0};
    REQUIRE_FALSE(plate_bdf2(stopped_time, 0, current, direction, {m, m}, {}, plan));
    std::stop_source source;
    source.request_stop();
    const auto stopped = run(n, m, source.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    const auto retry = take(run(n, m));
    REQUIRE(retry.value.balance.original == zero);
    REQUIRE(retry.value.endpoint.position == r);
    REQUIRE(retry.value.endpoint.velocity == zero);
    REQUIRE(retry.value.kinematic == u);
}
} // namespace
