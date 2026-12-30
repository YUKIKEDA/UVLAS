#include "coupled/recovery_j1.hpp"

#include "coupled/initial_mass.hpp"
#include "structure/pg_chart_detail.hpp"

#include <cmath>
#include <map>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::shell;
using namespace structure::chart_detail;
using numeric::Code;
using numeric::Failure;
namespace flow = aero::detail;
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
void same(bool ok) {
    if (!ok)
        throw Failure(Code::StaleGeneration, "j1.recovery.action");
}
Rational exact(numeric::WordPair v) {
    if (!std::isfinite(v.hi) || !std::isfinite(v.lo))
        throw Code::Nonfinite;
    return Rational(v.hi) + Rational(v.lo);
}
void match(const aero::Position& x, const aero::Position& y) {
    for (unsigned k = 0; k < 3; ++k)
        same(exact(x[k]) == exact(y[k]));
}
std::pair<Rational, Rational> unpack(const flow::P1Enclosure& enclosure, Work& work) {
    if (!(enclosure.radius >= 0) || !std::isfinite(enclosure.radius) ||
        enclosure.exponent < -32768 || enclosure.exponent > 32768)
        throw Code::PrecisionUnresolved;
    const auto power = boost::multiprecision::cpp_int(1)
                       << static_cast<unsigned>(std::abs(enclosure.exponent));
    const Rational s = enclosure.exponent < 0 ? Rational(1, power) : Rational(power);
    const Rational value = exact(enclosure.center) * s, width = Rational(enclosure.radius) * s;
    work.check(value);
    work.check(width);
    return {value, width};
}
void verify_flow(const TransientModel& m, const TransientInput& x, const TransientAction& a,
                 const RecoveryLimits& limits, Work& w) {
    const auto& f = a.flow.value;
    same(x.parent && x.parent == a.parent && a.candidate && x.key == a.candidate->grid().key &&
         a.aerodynamic.key == x.key && x.time == a.candidate->current().time &&
         f.candidate == a.candidate->wake() && f.parent == x.parent->wake() &&
         f.density == m.air_density && x.parent->matches_model(m) && a.candidate->matches_model(m));
    const auto& model = f.candidate->model();
    auto key = m.grid.key;
    key.trial = x.key.trial;
    same(key == x.key && m.grid.chordwise == a.candidate->grid().chordwise &&
         m.grid.spanwise == a.candidate->grid().spanwise && model.id.value == m.growth.id.value &&
         model.input_revision == m.growth.input_revision && model.transport == m.growth.transport &&
         exact(model.step) == m.plate.step && exact(model.step) == exact(m.growth.step) &&
         exact(model.radius) == exact(m.growth.radius) && m.plate.step > 0 &&
         f.parent->epoch().value + 1 == f.candidate->epoch().value);
    match(f.wind, x.wind);
    match(f.origin, x.origin);
    if (!f.candidate->transport_converged())
        throw Failure(Code::NonlinearUnconverged, "j1.recovery.transport");
    same(f.candidate->rows().size() == x.positions.size());
    if (x.positions.size() > limits.transient.flow.growth.material_points)
        throw Code::ResourceExceeded;
    storage<flow::MaterialPosition>(w, x.positions.size());
    std::map<aero::Material, aero::Position> positions;
    for (const auto& row : x.positions) {
        w.charge();
        same(positions.emplace(row.id, row.position).second);
    }
    for (const auto& row : f.candidate->rows()) {
        w.charge();
        auto i = positions.find(row.id);
        same(i != positions.end());
        match(row.position, i->second);
    }
    const auto n = f.rows.size();
    same(n == f.candidate->circulation().size() && n == f.parent->circulation().size() &&
         n == static_cast<std::uint64_t>(m.grid.chordwise) * m.grid.spanwise);
    if (n > limits.transient.flow.max_panels)
        throw Code::ResourceExceeded;
    const double scale = limits.transient.flow.velocity_scale;
    const auto width = limits.transient.flow.output_width;
    if (!std::isfinite(scale) || scale <= 0 || !std::isfinite(width) || width < 0)
        throw Code::InvalidInput;
    storage<flow::EndpointRow>(w, n);
    storage<PgTriple>(w, n, 3);
    PgValues stencil(n);
    for (const auto& v : f.candidate->circulation())
        stencil.at(v.face.value)[0] = exact(v.gamma);
    for (const auto& v : f.parent->circulation())
        stencil.at(v.face.value)[1] = exact(v.gamma);
    if (!f.parent->epoch().value) {
        for (const auto& v : x.parent->initial()) {
            auto& s = stencil.at(v.face.value);
            s[2] = s[1] - m.plate.step * exact(v.rate);
        }
    } else {
        same(n == f.parent->prior_circulation().size());
        for (const auto& v : f.parent->prior_circulation())
            stencil.at(v.face.value)[2] = exact(v.gamma);
    }
    storage<unsigned char>(w, n);
    std::vector<unsigned char> seen(n);
    for (const auto& row : f.rows) {
        const auto& station = row.equation.station;
        for (const auto& xyz : {station.location, station.chord_tangent, station.span_tangent,
                                station.surface_velocity})
            for (const auto& xk : xyz)
                w.check(exact(xk));
        const auto i = station.face.value;
        same(i < n && !seen[i]);
        seen[i] = 1;
        const auto& s = stencil[i];
        same(std::isfinite(row.equation.circulation) && Rational(row.equation.circulation) == s[0]);
        const auto [value, radius] = unpack(row.rate, w);
        const Rational rate = (3 * s[0] - 4 * s[1] + s[2]) / (2 * m.plate.step);
        w.check(rate);
        same(abs(value - rate) <= radius);
        const auto [r, dr] = unpack(row.equation.residual, w);
        if (2 * radius > Rational(width) || 2 * dr > Rational(width))
            throw Code::PrecisionUnresolved;
        if (abs(r) + dr > Rational(1e-11) * Rational(scale))
            throw Failure(Code::LinearUnconverged, "j1.recovery.flow");
    }
}
void zero(const PgValues& values, Work& w) {
    for (const auto& x : values) {
        w.charge();
        if (x != PgTriple{})
            throw Failure(Code::LinearUnconverged, "j1.recovery.equilibrium");
    }
}
void history(const PlateHistory& x, const PlateHistory& y) {
    same(x.id == y.id && x.origin == y.origin && x.time == y.time && x.position == y.position &&
         x.velocity == y.velocity);
}
void cap(const Rational& limit, Work& w) {
    w.check(limit);
    if (limit < 0)
        throw Code::InvalidInput;
}
DynamicAction replay(const TransientModel& model, const TransientInput& x, const TransientAction& a,
                     const RecoveryLimits& limits, RecoveredEndpoint& out, Work& w) {
    const auto& chart = model.plate.trial.chart;
    const auto& d = chart.data();
    const auto n = chart.equations().data().columns;
    const auto nf = d.free_columns.size();
    validate(x.structure.load, d.id, n, w);
    storage<PgTriple>(w, 5ULL * n + nf, 3);
    MovingWing map{};
    map.value.key = x.key;
    map.value.kinematics = a.flow.value.mapping;
    map.value.error = a.mapping_error;
    auto air = take(plate_forces(map, a.flow.value, limits.transient.mapping.actions, w.stop));
    same(air.force == a.aerodynamic.value.force && air.width == a.aerodynamic.value.width &&
         air.force.size() == n && air.width.size() == n);
    out.total_force = std::move(air.force);
    out.force_width = air.width;
    for (std::size_t i = 0; i < n; ++i) {
        add(out.total_force[i], x.structure.load.values[i], 1, w);
        for (const auto& y : air.width[i])
            if (y < 0 || y > limits.transient.value.original)
                throw Code::PrecisionUnresolved;
    }
    const PgValues zero_free(nf), zero_full(n);
    const auto& p = *x.parent;
    auto result = take(plate_bdf2(
        model.plate, x.time, {x.structure.position, x.structure.velocity, {d.id, out.total_force}},
        {{d.id, zero_free}, {d.id, zero_free}, {d.id, zero_full}}, {p.current(), p.earlier()}, {},
        limits.transient.plate, w.stop, limits.transient.projection));
    same(result.internal_width == a.structure.internal_width);
    out.internal_width = result.internal_width;
    for (auto& row : air.width)
        for (auto& v : row) {
            v += out.internal_width;
            w.check(v);
            if (v > limits.transient.value.original)
                throw Code::PrecisionUnresolved;
        }
    const auto& y = result.value;
    const auto& old = a.structure.value;
    history(y.endpoint, old.endpoint);
    history(y.endpoint, a.candidate->current());
    history(p.current(), a.candidate->earlier());
    const auto& b = y.balance;
    same(y.position == old.position && y.kinematic == old.kinematic &&
         b.acceleration == old.balance.acceleration && b.inertia == old.balance.inertia &&
         b.original == old.balance.original && b.dual.free_force == old.balance.dual.free_force &&
         b.dual.lambda == old.balance.dual.lambda && b.support == old.balance.support);
    // Do not allow a corrected acceleration to hide a failed Newton step.
    validate({d.id, a.reduced_width}, d.id, nf, w);
    for (const auto& pivot : d.pivots) {
        const Rational diagonal = abs(pivot.upper[pivot.diagonal].weight);
        for (const auto& t : pivot.upper)
            if (t.column != pivot.column)
                add(air.width[t.column], air.width[pivot.column], abs(t.weight) / diagonal, w);
    }
    PgValues unit;
    for (std::size_t i = 0; i < nf; ++i) {
        auto& reduced = air.width[d.free_columns[i]];
        if (std::ranges::any_of(
                reduced, [&](const auto& xk) { return xk > limits.transient.value.reduced; })) {
            // Reconstruct this absolute column sum from the original force
            // bounds, not from intermediate pivot magnitudes.
            if (unit.empty()) {
                storage<PgTriple>(w, nf, 3);
                unit.resize(nf);
            }
            unit[i][0] = 1;
            const auto column =
                take(chart.tangent({d.id, unit}, limits.transient.plate.chart, w.stop));
            unit[i][0] = 0;
            reduced = {};
            for (std::size_t j = 0; j < n; ++j) {
                w.charge();
                auto radius = out.force_width[j];
                for (auto& component : radius)
                    component += out.internal_width;
                add(reduced, radius, abs(column[j][0]), w);
            }
        }
        same(a.reduced_width[i] == reduced);
        for (unsigned k = 0; k < 3; ++k) {
            const auto& width = a.reduced_width[i][k];
            if (width > limits.transient.value.reduced)
                throw Code::PrecisionUnresolved;
            if (abs(y.kinematic[i][k]) > limits.kinematic ||
                abs(b.dual.free_force[i][k]) + width > limits.force)
                throw Failure(Code::NonlinearUnconverged, "j1.recovery.discrete");
        }
    }
    return std::move(result.value);
}
} // namespace
numeric::Result<RecoveredEndpoint> recover_endpoint(const TransientModel& model,
                                                    const TransientInput& x,
                                                    const TransientAction& action,
                                                    const RecoveryLimits& limits,
                                                    const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{limits.work, stop};
        cap(limits.kinematic, w);
        cap(limits.force, w);
        cap(limits.acceleration_gap, w);
        cap(limits.transient.value.original, w);
        cap(limits.transient.value.reduced, w);
        verify_flow(model, x, action, limits, w);
        RecoveredEndpoint out{};
        auto y = replay(model, x, action, limits, out, w);
        const auto& chart = model.plate.trial.chart;
        const auto& eq = chart.equations();
        const auto id = chart.data().id;
        const auto g = eq.data().id;
        const auto c = limits.transient.plate.chart;
        zero(take(eq.residual({g, y.position}, c, stop)), w);
        zero(take(eq.apply({g, y.endpoint.velocity}, c, stop)), w);
        out.dh_v = std::move(y.balance.acceleration);
        zero(take(eq.apply({g, out.dh_v}, c, stop)), w);
        // M D_h v - (M D_h v + f_int - Q_ext - Qa) uses exactly the
        // endpoint's retained aerodynamic load, including D_h Gamma.
        auto net = std::move(y.balance.inertia);
        for (std::size_t i = 0; i < net.size(); ++i)
            add(net[i], y.balance.original[i], -1, w);
        auto mass =
            take(initial::assemble_mass(model.plate, {limits.max_unknowns, 0}, limits.work, stop));
        out.a_bal =
            take(initial::equilibrate(model.plate, std::move(mass), {id, net}, limits.work, stop));
        zero(take(eq.apply({g, out.a_bal}, c, stop)), w);
        auto residual = take(
            plate_mass(model.plate.trial, model.plate.density, {id, out.a_bal}, limits.work, stop));
        out.difference = std::move(y.balance.original);
        for (std::size_t i = 0; i < net.size(); ++i) {
            add(residual[i], net[i], -1, w);
            out.difference[i] = out.a_bal[i];
            add(out.difference[i], out.dh_v[i], -1, w);
            for (const auto& v : out.difference[i])
                if (abs(v) > limits.acceleration_gap)
                    throw Failure(Code::NonlinearUnconverged, "j1.recovery.gap");
        }
        auto dual = take(chart.transpose({id, residual}, c, stop));
        zero(dual.free_force, w);
        out.lambda_bal = std::move(dual.lambda);
        for (auto& row : out.lambda_bal) {
            w.charge();
            for (auto& component : row)
                component = -component;
        }
        auto ct = take(eq.transpose({g, out.lambda_bal}, c, stop));
        for (std::size_t i = 0; i < net.size(); ++i)
            add(ct[i], residual[i], 1, w);
        zero(ct, w);
        out.support = std::move(residual);
        out.rows = action.flow.value.rows;
        out.candidate = action.candidate;
        w.charge();
        return out;
    });
}
numeric::Result<RecoveredEndpoint> recover_step(const TransientModel& m, const TransientSeed& s,
                                                const TransientStep& step,
                                                const RecoveryLimits& limits,
                                                const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{limits.work, stop};
        const auto& next = step.endpoint.candidate;
        same(next && s.parent && step.endpoint.parent == s.parent);
        auto key = s.key;
        same(next->grid().key.trial >= key.trial);
        key.trial = next->grid().key.trial;
        const auto id = s.position.id;
        const auto rows = next->wake()->rows();
        storage<flow::MaterialPosition>(w, rows.size());
        std::vector<flow::MaterialPosition> positions;
        positions.reserve(rows.size());
        for (const auto& row : rows) {
            w.charge();
            positions.push_back({row.id, row.position});
        }
        const TransientInput input{s.parent,
                                   key,
                                   next->current().time,
                                   {{id, step.free_position}, {id, step.free_velocity}, s.load},
                                   positions,
                                   s.wind,
                                   s.origin};
        return take(recover_endpoint(m, input, step.endpoint, limits, stop));
    });
}
} // namespace uvlas::coupled::j1
