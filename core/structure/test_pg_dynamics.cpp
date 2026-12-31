#include "structure/pg_dynamics.hpp"
#include "structure/pg_history.hpp"
#include "structure/pg_stiffness.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <boost/hash2/sha2.hpp>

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
TEST_CASE("Wide shared denominators preserve every Cartesian component of consistent inertia",
          "[pg][SH-D03][J1-D01]") {
    const auto& p = specimen();
    const auto id = p.chart.data().id;
    const auto apply = [&](const PgValues& x) {
        return take(plate_mass(p.trial(), rho, {id, x}, cap));
    };
    using Z = boost::multiprecision::cpp_int;
    const Z d = (Z(1) << 8192) - 1;
    const std::array<Q, 3> scale{Q(d / 7, d), Q(-d / 5, 3 * d), Q(1, 5 * d)};
    PgValues small(p.reference.size());
    for (std::size_t i = 0; i < small.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            small[i][k] = Q(i + 1, k + 2) - 3;
    // Each Cartesian component has the same scalar mass operator.
    // Apply it before scaling to avoid using large input denominators in the oracle.
    auto expected = apply(small);
    for (std::size_t i = 0; i < small.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            expected[i][k] *= scale[k];
            small[i][k] *= scale[k];
        }
    REQUIRE(apply(small) == expected);
    // A common scale can be wider than either legal component.
    // The two axes stay independent even with a smaller width budget.
    PgValues mixed(p.reference.size());
    mixed.front()[0] = Q(1, (Z(1) << 2200) - 1);
    mixed.front()[1] = Z(1) << 2200;
    auto narrow = cap;
    narrow.integer_bits = 4096;
    const auto unscaled = take(plate_mass(p.trial(), rho, {id, mixed}, narrow));
    REQUIRE(unscaled == apply(mixed));
    mixed.front()[1] = Q(1, (Z(1) << 2199) - 1);
    const auto coprime = take(plate_mass(p.trial(), rho, {id, mixed}, narrow));
    REQUIRE(coprime == apply(mixed));
    narrow.integer_bits = 2048;
    const auto exhausted = plate_mass(p.trial(), rho, {id, mixed}, narrow);
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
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
TEST_CASE(
    "A projected BDF2 point preserves exact primal and directional fields and rejects mixed inputs",
    "[pg][J1-D01][J1-D02][J1-D05][J1-D08]") {
    const auto& p = specimen();
    DynamicPlate model{p.trial(), rho, dt};
    const auto id = p.chart.data().id;
    auto r = position(p, Q(1, 8)), v = p.free(axial(p, 1)), f = axial(p, 2);
    const PlateEndpoint state{{id, r}, {id, v}, {id, f}};
    PlateHistory parent{id, dt, position(p, Q(1, 12)), axial(p, 2), PlateOrigin::Physical};
    PlateHistory earlier{id, 0, position(p, 0), axial(p, 3), PlateOrigin::Physical};
    const auto direction = p.free(axial(p, Q(1, 5))), velocity = p.free(axial(p, -1)),
               load = axial(p, 3);
    PlateEndpoint delta{{id, direction}, {id, velocity}, {id, load}};
    const auto blank = PgValues(v.size());
    const auto unloaded = PgValues(f.size());
    const PlateEndpoint zero{{id, blank}, {id, blank}, {id, unloaded}};
    Bdf2Point point;
    auto projection = cap;
    auto run = [&](PlateEndpoint dx, Bdf2Point* fixed, std::stop_token token = {}) {
        return plate_bdf2(model, 2 * dt, state, dx, {parent, earlier}, {}, plan, token, projection,
                          fixed);
    };
    const auto compare = [](const DynamicAction& a, const DynamicAction& b) {
        REQUIRE(a.endpoint.id == b.endpoint.id);
        REQUIRE(a.endpoint.time == b.endpoint.time);
        REQUIRE(a.endpoint.origin == b.endpoint.origin);
        REQUIRE(a.endpoint.velocity == b.endpoint.velocity);
        REQUIRE(a.endpoint.position == b.endpoint.position);
        REQUIRE(a.kinematic == b.kinematic);
        REQUIRE(a.position == b.position);
        REQUIRE(a.balance.acceleration == b.balance.acceleration);
        REQUIRE(a.balance.inertia == b.balance.inertia);
        REQUIRE(a.balance.original == b.balance.original);
        REQUIRE(a.balance.dual.free_force == b.balance.dual.free_force);
        REQUIRE(a.balance.dual.lambda == b.balance.dual.lambda);
        REQUIRE(a.balance.support == b.balance.support);
    };
    std::stop_source cancel;
    cancel.request_stop();
    REQUIRE_FALSE(run(zero, &point, cancel.get_token()));
    REQUIRE_FALSE(point.bound());
    const auto seed = take(run(zero, &point));
    REQUIRE(point.bound());
    const auto reference = take(run(delta, nullptr));
    auto replay = take(run(delta, &point));
    compare(seed.value, reference.value);
    compare(replay.value, reference.value);
    compare(replay.derivative, reference.derivative);
    REQUIRE(replay.internal_width == reference.internal_width);
    REQUIRE(replay.derivative_width == reference.derivative_width);
    REQUIRE(replay.derivative_width != seed.derivative_width);
    // Editing the public result or caller-owned data cannot alter the retained state.
    replay.value.position.clear();
    const auto stale = [&] {
        const auto result = run(delta, &point);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::StaleGeneration);
    };
    const Q tiny(1, boost::multiprecision::cpp_int(1) << 80);
    for (auto* values : {&r, &v, &f, &parent.position, &earlier.velocity}) {
        values->at(0)[0] += tiny;
        stale();
        values->at(0)[0] -= tiny;
    }
    model.density += 1;
    stale();
    model.density -= 1;
    model.trial.material.young += 1;
    stale();
    model.trial.material.young -= 1;
    --projection.actions;
    stale();
    ++projection.actions;
    const auto stopped = run(delta, &point, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    const auto retry = take(run(zero, &point));
    compare(seed.value, retry.value);
    compare(seed.derivative, retry.derivative);
    REQUIRE(retry.derivative_width == seed.derivative_width);
}
TEST_CASE("Projected BDF2 applies every original column on a single exact reference grid",
          "[pg][J1-D01][J1-D02][J1-D05][J1-D08]") {
    const auto& p = specimen();
    const DynamicPlate model{p.trial(), rho, dt};
    const auto id = p.chart.data().id;
    const auto r = position(p, Q(1, 8));
    const PgValues zero(r.size()), blank(p.reference.size());
    const PlateEndpoint state{{id, r}, {id, zero}, {id, blank}};
    const PlateHistory parent{id, dt, r, blank, PlateOrigin::Physical};
    const PlateHistory earlier{id, 0, r, blank, PlateOrigin::Physical};
    PgValues v(r.size());
    for (std::size_t i = 0; i < v.size(); ++i) {
        v[i] = {Q(i + 1, 128), -Q(i + 2, 7), Q((i * 11) % 13, 17)};
    }
    const PlateEndpoint dx{{id, v}, {id, zero}, {id, blank}};
    const auto result =
        take(plate_bdf2(model, 2 * dt, state, dx, {parent, earlier}, {}, plan, {}, cap));
    const auto full = take(PlateStiffness::original(model.trial, 256, plan));
    const auto base = take(p.chart.position({id, r}, cap));
    const auto matrix = take(full.assemble({p.chart.equations().data().id, base}, cap));
    const auto lifted = take(p.chart.tangent({id, v}, cap));
    REQUIRE(lifted == result.derivative.position);
    REQUIRE(lifted.size() * 3 == matrix.order);
    // Uniform integer grid over all Cartesian coordinates, independent
    // of the free/pivot partition and order used by the dynamic action.
    PlateInteger den = 1;
    Q magnitude = 0;
    for (const auto& row : lifted)
        for (const auto& x : row) {
            den = boost::multiprecision::lcm(den, denominator(x));
            magnitude += abs(x);
        }
    REQUIRE(den > 128 * 7 * 17);
    REQUIRE(result.derivative_width == magnitude * matrix.tangent_error);
    std::vector<PlateInteger> scaled;
    for (const auto& row : lifted)
        for (const auto& x : row)
            scaled.push_back(numerator(x) * (den / denominator(x)));
    const auto& force = result.derivative.balance.original;
    for (std::size_t i = 0; i < scaled.size(); ++i) {
        PlateInteger sum = 0;
        for (std::size_t j = 0; j < scaled.size(); ++j) {
            const auto h = std::max(i, j);
            sum += matrix.tangent.at(h * (h + 1) / 2 + std::min(i, j)) * scaled[j];
        }
        REQUIRE(force.at(i / 3)[i % 3] == Q(sum, den) * matrix.scale);
    }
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

constexpr HistoryLimits history_cap{10000000, cap, cap};
template <class T>
void rejected_history(const uvlas::numeric::Result<T>& result, Code code) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
void same_action(const DynamicAction& x, const DynamicAction& y) {
    REQUIRE(x.endpoint.id == y.endpoint.id);
    REQUIRE(x.endpoint.origin == y.endpoint.origin);
    REQUIRE(x.endpoint.time == y.endpoint.time);
    REQUIRE(x.endpoint.position == y.endpoint.position);
    REQUIRE(x.endpoint.velocity == y.endpoint.velocity);
    REQUIRE(x.position == y.position);
    REQUIRE(x.kinematic == y.kinematic);
    REQUIRE(x.balance.acceleration == y.balance.acceleration);
    REQUIRE(x.balance.inertia == y.balance.inertia);
    REQUIRE(x.balance.original == y.balance.original);
    REQUIRE(x.balance.dual.free_force == y.balance.dual.free_force);
    REQUIRE(x.balance.dual.lambda == y.balance.dual.lambda);
    REQUIRE(x.balance.support == y.balance.support);
}
void seal(PlateBytes& body) {
    boost::hash2::sha2_256 hash;
    hash.update(body.data(), body.size());
    const auto digest = hash.result();
    body.insert(body.end(), digest.begin(), digest.end());
}
PlateBytes suffix(const PgValues& values) {
    PlateBytes result;
    const auto frame = [&](const std::string& text) {
        auto n = static_cast<std::uint64_t>(text.size());
        for (unsigned j = 0; j < 64; j += 8)
            result.push_back(static_cast<unsigned char>((n >> j) & 255U));
        for (auto c : text)
            result.push_back(static_cast<unsigned char>(c));
    };
    for (const auto& x : values)
        for (const auto& a : x) {
            frame(numerator(a).str());
            frame(denominator(a).str());
        }
    return result;
}
TEST_CASE(
    "Startup, first and later plate histories resume with the same BDF2 and Cartesian reactions",
    "[pg][IO4-06][J1-D01][J1-D03][J1-D08]") {
    const auto& p = specimen();
    const auto id = p.chart.data().id;
    const DynamicPlate model{p.trial(), rho, dt};
    const auto r = position(p, 0), u = p.free(axial(p, 1)), a = axial(p, 2);
    const auto load = take(plate_mass(p.trial(), rho, {id, a}, cap));
    const PlateEndpoint initial{{id, r}, {id, u}, {id, load}};
    const auto start = take(plate_start(model, 0, initial, {id, a}, plan));
    const PlateHistoryKey zero{{17}, 0, PlatePhase::Start};
    const auto bytes = take(save_plate_history(model, zero, start, history_cap));
    const auto warm = take(restore_plate_history(model, zero, bytes, history_cap));
    REQUIRE_FALSE(warm.witness);
    REQUIRE(warm.previous.origin == PlateOrigin::Taylor);
    REQUIRE(warm.previous.time == -dt);
    REQUIRE(warm.previous.velocity == axial(p, Q(4, 5)));
    REQUIRE(warm.acceleration == a);
    const PlateEndpoint direction{{id, u}, {id, u}, {id, load}};
    // v(t)=(1+t)^2; r1=0.114, r2=0.248 and r3=152/375 solve
    // 3*r_j = 2*h*v_j + 4*r_(j-1) - r_(j-2), starting at 0,-h.
    const auto advance = [&](PlateStencil history, const Q& time, const Q& shift) {
        const auto x = position(p, shift), v = p.free(axial(p, (1 + time) * (1 + time)));
        const PlateEndpoint trial{{id, x}, {id, v}, {id, load}};
        return take(plate_bdf2(model, time, trial, direction, history, {}, plan));
    };
    const PlateStencil h0{start.initial, start.auxiliary};
    const auto first = advance(h0, dt, Q(57, 500));
    same_action(first.value, advance(warm.next(), dt, Q(57, 500)).value);
    REQUIRE(first.value.balance.acceleration == axial(p, Q(43, 20)));
    const PlateHistoryKey one{{18}, dt, PlatePhase::First};
    const auto b1 = take(save_plate_history(model, one, first.value, h0, history_cap));
    const auto y1 = take(restore_plate_history(model, one, b1, history_cap));
    REQUIRE(y1.witness);
    REQUIRE(y1.witness->origin == PlateOrigin::Taylor);
    REQUIRE(y1.acceleration == first.value.balance.acceleration);
    const PlateStencil h1{first.value.endpoint, start.initial};
    const auto second = advance(h1, 2 * dt, Q(31, 125));
    same_action(second.value, advance(y1.next(), 2 * dt, Q(31, 125)).value);
    REQUIRE(second.value.balance.acceleration == axial(p, Q(12, 5)));
    const PlateHistoryKey two{{19}, 2 * dt, PlatePhase::Regular};
    const auto b2 = take(save_plate_history(model, two, second.value, h1, history_cap));
    const auto y2 = take(restore_plate_history(model, two, b2, history_cap));
    REQUIRE(y2.witness);
    REQUIRE(y2.witness->origin == PlateOrigin::Physical);
    REQUIRE(y2.current.velocity == axial(p, Q(36, 25)));
    REQUIRE(y2.previous.velocity == axial(p, Q(121, 100)));
    REQUIRE(y2.witness->velocity == axial(p, 1));
    REQUIRE(y2.acceleration == second.value.balance.acceleration);
    REQUIRE(y2.kinematic == PgValues(r.size()));
    const auto uninterrupted =
        advance({second.value.endpoint, first.value.endpoint}, 3 * dt, Q(152, 375));
    const auto resumed = advance(y2.next(), 3 * dt, Q(152, 375));
    REQUIRE(resumed.value.balance.acceleration == axial(p, Q(13, 5)));
    REQUIRE(resumed.value.kinematic == PgValues(r.size()));
    same_action(uninterrupted.value, resumed.value);
    same_action(uninterrupted.derivative, resumed.derivative);
    // A valid digest must not make missing history, stale metadata or a
    // first-order replacement for the accepted acceleration acceptable.
    const auto reject = [&](PlateBytes copy, Code expected) {
        seal(copy);
        rejected_history(restore_plate_history(model, two, copy, history_cap), expected);
    };
    auto raw = b2;
    raw.resize(raw.size() - 32);
    const auto expected = suffix(axial(p, Q(12, 5)));
    REQUIRE(raw.size() > expected.size());
    REQUIRE(std::equal(expected.rbegin(), expected.rend(), raw.rbegin()));
    // Omit the complete physical sample at t=0 while retaining the two
    // parents and the entire defect/acceleration suffix.
    const auto tail = expected.size() + suffix(PgValues(r.size())).size();
    const auto oldest = 8 + 18 + suffix(r).size() + suffix(axial(p, 1)).size() +
                        suffix(p.reference).size() + suffix(u).size();
    REQUIRE(raw.size() > tail + oldest);
    auto missing = raw;
    const auto end = missing.end() - static_cast<std::ptrdiff_t>(tail);
    missing.erase(end - static_cast<std::ptrdiff_t>(oldest), end);
    reject(std::move(missing), Code::CheckpointCorrupt);
    // Replace one Cartesian or free component without changing its paired representation.
    const auto change_zero = [&](std::size_t offset, std::size_t length) {
        auto mismatch = raw;
        const std::array<unsigned char, 18> encoded{1, 0, 0, 0, 0, 0, 0, 0, '0',
                                                    1, 0, 0, 0, 0, 0, 0, 0, '1'};
        auto part = std::span{mismatch}.subspan(raw.size() - offset, length);
        const auto found = std::ranges::search(part, encoded);
        REQUIRE_FALSE(found.empty());
        found.begin()[8] = '1';
        reject(std::move(mismatch), Code::CheckpointCorrupt);
    };
    const auto speed_bytes = suffix(u).size();
    const auto position_bytes = suffix(p.reference).size();
    change_zero(tail + speed_bytes, speed_bytes);
    change_zero(tail + speed_bytes + position_bytes, position_bytes);
    change_zero(tail, tail - expected.size());
    auto partial = raw;
    partial.resize(partial.size() - expected.size());
    reject(partial, Code::CheckpointCorrupt);
    auto bdf1 = suffix(axial(p, Q(23, 10)));
    partial.insert(partial.end(), bdf1.begin(), bdf1.end());
    reject(partial, Code::CheckpointCorrupt);
    // Header: epoch, phase, chart, total columns. The first sample starts
    // at 80 bytes + 19 each for 1/10 s and 17/3 kg/m^3. Its time is 1/5 s.
    auto later = raw;
    later.at(134) = '2';
    reject(std::move(later), Code::CheckpointCorrupt);
    for (auto offset : {8U, 16U, 32U, 72U, 118U, 134U}) {
        CAPTURE(offset);
        auto bad = raw;
        bad.at(offset) ^= 1;
        reject(std::move(bad), offset == 8
                                   ? Code::StaleGeneration
                                   : (offset == 16 || offset == 32 ? Code::CheckpointIncompatible
                                                                   : Code::CheckpointCorrupt));
    }
    auto extended = raw;
    extended.push_back(0);
    reject(extended, Code::CheckpointCorrupt);
    auto damaged = b2;
    damaged.back() ^= 1;
    rejected_history(restore_plate_history(model, two, damaged, history_cap),
                     Code::CheckpointCorrupt);
    rejected_history(restore_plate_history(model, two, {}, history_cap), Code::CheckpointCorrupt);
    rejected_history(restore_plate_history({p.trial(), rho, dt * 2}, two, b2, history_cap),
                     Code::CheckpointIncompatible);
    auto bad = second.value;
    bad.balance.acceleration = axial(p, Q(23, 10));
    rejected_history(save_plate_history(model, two, bad, h1, history_cap), Code::InvalidInput);
    auto small = history_cap;
    small.payload_bytes = b2.size();
    REQUIRE(take(save_plate_history(model, two, second.value, h1, small)) == b2);
    --small.payload_bytes;
    rejected_history(save_plate_history(model, two, second.value, h1, small),
                     Code::ResourceExceeded);
    rejected_history(restore_plate_history(model, two, b2, small), Code::ResourceExceeded);
    small = history_cap;
    small.storage.bytes = 0;
    rejected_history(restore_plate_history(model, two, b2, small), Code::ResourceExceeded);
    small = history_cap;
    small.storage.actions = 0;
    rejected_history(restore_plate_history(model, two, b2, small), Code::ResourceExceeded);
    small = history_cap;
    small.storage.integer_bits = 4;
    rejected_history(restore_plate_history(model, two, b2, small), Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    rejected_history(restore_plate_history(model, two, b2, history_cap, cancel.get_token()),
                     Code::Cancelled);
    rejected_history(
        save_plate_history(model, two, second.value, h1, history_cap, cancel.get_token()),
        Code::Cancelled);
    REQUIRE(take(save_plate_history(model, two, second.value, h1, history_cap)) == b2);
    REQUIRE(y2.acceleration == axial(p, Q(12, 5)));
}
} // namespace
