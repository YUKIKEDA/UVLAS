#include "coupled/history_vector.hpp"

#include "coupled/endpoint_radii.hpp"
#include "coupled/history_comparison.hpp"
#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"

#include <cmath>
#include <limits>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::chart_detail;
using Word = numeric::WordPair;
template <class T>
T checked(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
void finite(Word x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Failure(Code::InvalidInput, "j1.history.nonfinite");
}
double outward(const Q& gap) {
    double value = gap.convert_to<double>();
    if (gap < 0 || !std::isfinite(value))
        throw Code::PrecisionUnresolved;
    if (Q(value) < gap)
        value = std::nextafter(value, std::numeric_limits<double>::infinity());
    if (!std::isfinite(value) || Q(value) < gap)
        throw Code::PrecisionUnresolved;
    return value;
}
} // namespace
numeric::Result<void> HistoryProduct::require_complete() const noexcept {
    if (values.empty() || values.size() != component_error.size())
        return std::unexpected(Failure(Code::InvalidInput, "j1.history.size"));
    for (const auto& error : component_error)
        if (!error || !std::isfinite(*error) || *error < 0)
            return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.history.error"));
    return {};
}
numeric::Result<std::size_t> history_dimension(const TransientModel& m,
                                               const TransientParent::Owner& p) noexcept {
    return attempt([&] {
        if (!p || !p->wake() || !p->initial().empty())
            throw Code::InvalidInput;
        if (!p->matches_model(m))
            throw Code::StaleGeneration;
        const auto& w = *p->wake();
        const auto& chart = m.plate.trial.chart.data();
        if (p->current().id != chart.id || p->earlier().id != chart.id)
            throw Code::StaleGeneration;
        const auto te = w.geometry()->topology().trailing().size();
        if (w.bands().size() <= te || w.prior_circulation().size() != w.circulation().size())
            throw Code::InvalidInput;
        std::size_t n = w.bands().size() - te;
        auto add = [&](std::size_t count, std::size_t stride) {
            if (count > (std::numeric_limits<std::size_t>::max() - n) / stride)
                throw Code::ResourceExceeded;
            n += stride * count;
        };
        add(chart.free_columns.size(), 12);
        add(w.circulation().size(), 2);
        add(w.rows().size(), 6);
        return n;
    });
}
namespace {
StepVariation decode(const TransientModel& m, const TransientParent::Owner& parent,
                     std::span<const Word> values, const TransientLimits& limits, Work& work,
                     const std::stop_token& stop) {
    const auto& chart = m.plate.trial.chart;
    const auto& columns = chart.data().free_columns;
    const auto& w = *parent->wake();
    const auto released =
        w.bands().first(w.bands().size() - w.geometry()->topology().trailing().size());
    storage<aero::detail::PastMotion>(work, w.rows().size());
    storage<aero::detail::BandVariation>(work, released.size());
    storage<std::array<aero::detail::CirculationVariation, 2>>(work, w.circulation().size());
    for (int i = 0; i < 2; ++i) {
        storage<PgTriple>(work, columns.size(), 3);
        storage<PgTriple>(work, chart.equations().data().columns, 3);
    }
    storage<PgTriple>(work, columns.size(), 3);
    auto input = values;
    auto read = [&] {
        work.charge();
        if (input.empty())
            throw Code::InvalidInput;
        const auto z = input.front();
        input = input.subspan(1);
        finite(z);
        return z;
    };
    auto free_field = [&] {
        PgValues field(columns.size());
        for (auto& row : field)
            for (auto& v : row) {
                const auto z = read();
                v = Q(z.hi) + Q(z.lo);
                work.check(v);
            }
        return field;
    };
    auto tangent = [&](const PgValues& v) {
        return checked(chart.tangent({chart.data().id, v}, limits.plate.chart, stop));
    };
    auto history = [&](const shell::PlateHistory& state) {
        return shell::PlateHistory{state.id, state.time, free_field(), tangent(free_field()),
                                   state.origin};
    };
    StepVariation d{};
    d.owner = parent;
    d.current = history(parent->current());
    d.earlier = history(parent->earlier());
    d.circulation.reserve(w.circulation().size());
    d.prior.reserve(w.prior_circulation().size());
    d.material.reserve(w.rows().size());
    d.released.reserve(released.size());
    for (const auto& g : w.circulation())
        d.circulation.push_back({g.face, read()});
    for (const auto& g : w.prior_circulation())
        d.prior.push_back({g.face, read()});
    for (const auto& r : w.rows())
        d.material.push_back({r.id, {read(), read(), read()}, {read(), read(), read()}});
    for (const auto& b : released)
        d.released.push_back({b.trailing, b.epoch, read()});
    if (!input.empty())
        throw Code::InvalidInput;
    return d;
}
} // namespace
numeric::Result<HistoryNormals> history_normals(const TransientModel& m,
                                                const TransientParent::Owner& parent,
                                                std::span<const Word> values,
                                                const TransientLimits& e,
                                                const std::stop_token& stop) noexcept {
    namespace flow = aero::detail;
    return attempt([&] {
        Work work{e.plate.integration, stop};
        work.charge();
        if (values.size() != checked(history_dimension(m, parent)))
            throw Code::InvalidInput;
        const auto& state = parent->current();
        const auto& prior = parent->earlier();
        if (state.position != prior.position || state.velocity != prior.velocity)
            throw Failure(Code::InvalidInput, "j1.normal.equilibrium");
        const auto& wake = parent->wake();
        const auto width = wake->front().size();
        const auto span = wake->geometry()->topology().trailing().size();
        if (!width || !span || wake->rows().size() % width || wake->bands().size() % span ||
            wake->rows().size() / width != (wake->bands().size() - span) / span)
            throw Code::StaleGeneration;
        auto d = decode(m, parent, values, e, work, stop);
        const auto& trial = m.plate.trial;
        const auto& chart = trial.chart;
        const auto grid = parent->grid();
        const auto columns = chart.equations().data().columns;
        for (unsigned i = 0; i < 2; ++i)
            storage<PgTriple>(work, columns, 3);
        const auto q = checked(chart.position({state.id, state.position}, e.plate.chart, stop));
        storage<flow::MaterialPosition>(work, d.material.size());
        storage<flow::BandVariation>(work, d.released.size());
        storage<flow::Motion>(work, wake->geometry()->topology().input().points.size());
        for (unsigned i = 0; i < 3; ++i)
            storage<flow::WingRowVariation>(work, d.circulation.size());
        std::vector<flow::MaterialPosition> material(d.material.size());
        std::vector<flow::BandVariation> released(d.released.size());
        enum class Part { Current, Surviving, Retired };
        const auto evaluate = [&](Part part) {
            const bool now = part == Part::Current;
            const bool tail = part == Part::Retired;
            auto& v = now ? d.current : d.earlier;
            auto& gamma = now ? d.circulation : d.prior;
            if (tail) {
                std::ranges::fill(v.position, PgTriple{});
                std::ranges::fill(v.velocity, PgTriple{});
                for (auto& g : gamma)
                    g.delta = {};
            }
            const auto dq = checked(chart.tangent({v.id, v.position}, e.plate.chart, stop));
            const auto measured = checked(
                mapping::measured_wing(trial.patch, grid, {grid.key, q, state.velocity, {1}},
                                       {grid.key, dq, v.velocity, {1}}, e.mapping, stop));
            const auto& wing = measured.motion;
            std::vector<flow::Motion> bound;
            bound.reserve(wing.bound.size());
            for (const auto& b : wing.bound) {
                work.charge();
                bound.push_back({b.point, b.location});
            }
            // Rows are oldest first. A surviving particle in row j-1
            // was in age slot j one step ago, on the same trailing line.
            for (std::size_t i = 0; i < material.size(); ++i) {
                work.charge();
                const auto& x = d.material[i];
                material[i] = {x.id, {}};
                if (now || (tail && i < width))
                    material[i].position = x.position;
                if (part == Part::Surviving && i >= width) {
                    const auto& old = d.material[i - width];
                    if (old.id.point != x.id.point || !x.id.epoch.value ||
                        old.id.epoch.value != x.id.epoch.value - 1)
                        throw Code::StaleGeneration;
                    material[i].position = old.previous;
                }
            }
            for (std::size_t i = 0; i < released.size(); ++i) {
                work.charge();
                const auto& b = d.released[i];
                released[i] = {b.trailing, b.epoch, {}};
                if (now || (tail && i < span))
                    released[i].mu = b.mu;
                if (part == Part::Surviving && i >= span) {
                    const auto& old = d.released[i - span];
                    if (old.trailing != b.trailing || !b.epoch.value ||
                        old.epoch.value != b.epoch.value - 1)
                        throw Code::StaleGeneration;
                    released[i].mu = old.mu;
                }
            }
            const flow::NormalDirection direction{bound, material, released, gamma, wing.stations};
            auto result = checked(flow::normal_tangent(wake, wake->wind(), wing.value.stations,
                                                       direction, e.flow, stop));
            storage<Q>(work, gamma.size(), 1);
            auto widths = checked(mapping::normal_radii(
                m, parent, measured, direction,
                {work.cap.rows, work.cap.integer_bits, work.cap.actions - work.actions}, stop));
            work.charge(widths.actions);
            if (widths.normal_speed.size() != result.rows.size())
                throw Code::StaleGeneration;
            return NormalContribution{std::move(result), std::move(widths.normal_speed)};
        };
        return HistoryNormals{evaluate(Part::Current), evaluate(Part::Surviving),
                              evaluate(Part::Retired)};
    });
}
numeric::Result<std::vector<ModalNormal>>
combine_normals(const HistoryNormals& real, const HistoryNormals& imag, numeric::Multiplier z,
                PgTraceLimits limits, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits, stop};
        work.charge();
        finite(z.real);
        finite(z.imag);
        const Q a = Q(z.real.hi) + Q(z.real.lo);
        const Q b = Q(z.imag.hi) + Q(z.imag.lo);
        work.check(a);
        work.check(b);
        const auto n = real.current.tangent.rows.size();
        if ((a == 0 && b == 0) || !n)
            throw Code::InvalidInput;
        if (n > limits.rows)
            throw Code::ResourceExceeded;
        storage<ModalNormal>(work, n, 12);
        std::vector<ModalNormal> out;
        out.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            work.charge();
            const auto face = real.current.tangent.rows[i].face;
            auto read = [&](const NormalContribution& c) {
                if (c.tangent.rows.size() != n || c.tangent.rows[i].face != face ||
                    c.mapping.size() != n)
                    throw Code::StaleGeneration;
                const auto [value, local] = grid::read(c.tangent.rows[i].residual);
                return NormalInterval{value, local, c.mapping[i]};
            };
            auto validate = [&](const NormalInterval& r) {
                if (r.local < 0 || r.mapping < 0)
                    throw Code::PrecisionUnresolved;
                work.check(r.center);
                work.check(r.local);
                work.check(r.mapping);
                work.check(abs(r.center) + r.local + r.mapping);
            };
            const auto u = read(real.surviving), v = read(imag.surviving);
            validate(u);
            validate(v);
            auto previous = [&](const Q& x, const Q& y, NormalInterval tail) {
                validate(tail);
                tail.center += x * u.center + y * v.center;
                tail.local += abs(x) * u.local + abs(y) * v.local;
                tail.mapping += abs(x) * u.mapping + abs(y) * v.mapping;
                validate(tail);
                return tail;
            };
            auto r = read(real.current), s = read(imag.current);
            validate(r);
            validate(s);
            out.push_back(
                {face,
                 {std::move(r), std::move(s)},
                 {previous(a, -b, read(real.retired)), previous(b, a, read(imag.retired))}});
        }
        return out;
    });
}
numeric::Result<HistoryProduct>
apply_history_vector(const TransientModel& m, const TransientInput& x,
                     aero::detail::FixedAge window, std::span<const Word> values,
                     const Rational& limit, const TransientControls& c, const std::stop_token& stop,
                     numeric::ExecutionBudget* execution, FixedAgeWorkspace* reusable,
                     const HistoryVerification* certification) noexcept {
    return attempt([&] {
        Work work{c.endpoint.plate.integration, stop};
        work.check(limit);
        if (limit < 0 || values.size() != checked(history_dimension(m, x.parent)))
            throw Code::InvalidInput;
        if (certification) {
            const auto valid =
                certification->comparison.admit(certification->live, certification->limits, m, x);
            if (!valid)
                throw valid.error();
        }
        storage<Word>(work, values.size());
        storage<std::optional<double>>(work, values.size());
        const auto& chart = m.plate.trial.chart;
        const auto& columns = chart.data().free_columns;
        auto d = decode(m, x.parent, values, c.endpoint, work, stop);
        auto step =
            checked(apply_fixed_age_linearization(m, x, d, window, c, stop, execution, reusable));
        std::optional<HistoryComparison::Bound> certified;
        if (certification)
            certified = checked(certification->comparison.bound(
                certification->limits, m, x, c.endpoint, d, step, stop, execution));
        std::size_t cursor = 0;
        const auto next_bound = [&]() -> std::optional<double> {
            if (!certified)
                return {};
            return outward(certified->state.absolute.at(cursor++));
        };
        const auto& next = step.next;
        std::vector<Word> y;
        y.reserve(values.size());
        std::vector<std::optional<double>> errors;
        errors.reserve(values.size());
        Q peak{};
        auto put = [&](Word z, std::optional<double> error) {
            work.charge();
            finite(z);
            if (y.size() == values.size())
                throw Code::StaleGeneration;
            y.push_back(z);
            errors.push_back(error);
        };
        // Packing is the only source of error on the earlier state.
        // The new state additionally needs a forward bound on the solve.
        auto pack = [&](const PgValues& field, bool shift, bool velocity) {
            std::size_t component = 0;
            for (const auto& row : field)
                for (const auto& v : row) {
                    Q gap{};
                    const auto z = grid::pack(v, gap, limit);
                    peak = std::max(peak, gap);
                    if (shift)
                        put(z, outward(gap));
                    else if (certified) {
                        // Exact kinematic residual: delta u = 3 delta r / (2 h).
                        Q radius = certified->state.absolute.at(component++);
                        if (velocity)
                            radius *= 3 / (2 * m.plate.step);
                        put(z, outward(radius + gap));
                    } else
                        put(z, std::nullopt);
                }
        };
        for (const auto* h : {&next.current, &next.earlier}) {
            const bool shift = h == &next.earlier;
            pack(h->position, shift, false);
            PgValues v;
            v.reserve(columns.size());
            for (const auto i : columns)
                v.push_back(h->velocity.at(i));
            if (checked(chart.tangent({chart.data().id, v}, c.endpoint.plate.chart, stop)) !=
                h->velocity)
                throw Failure(Code::PrecisionUnresolved, "j1.history.chart");
            pack(v, shift, true);
        }
        cursor = 3 * columns.size();
        for (const auto& g : next.circulation)
            put(g.delta, next_bound());
        for (const auto& g : next.prior)
            put(g.delta, 0.);
        // Use the trial stencil before the age IDs are rebound. A survivor
        // copies the old position verbatim. A new material point starts
        // at the parent's mapped TE, with its own conversion enclosure.
        const auto rows = step.action.candidate->wake()->rows();
        if (rows.size() != next.material.size())
            throw Code::StaleGeneration;
        const auto attached = outward(step.parent_mapping_error.metres);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& r = next.material[i];
            for (auto z : r.position)
                put(z, next_bound());
            const auto old = rows[i].stencil == aero::detail::Stencil::Birth ? attached : 0.;
            for (auto z : r.previous)
                put(z, old);
        }
        // Surviving strengths and the released signed parent circulation
        // are exact two-word copies. The new attached trace is not a slot.
        for (const auto& b : next.released)
            put(b.mu, 0.);
        if (y.size() != values.size() || (certified && cursor != certified->state.absolute.size()))
            throw Code::StaleGeneration;
        return HistoryProduct{std::move(y), peak, std::move(step), std::move(errors),
                              certified ? std::optional{certified->load} : std::nullopt};
    });
}
numeric::Result<std::vector<HistoryResidual>>
history_residuals(const TransientModel& m, const StepLinearization& step, PgTraceLimits limits,
                  const std::stop_token& stop) noexcept {
    namespace flow = aero::detail;
    using Kind = HistoryEquation;
    return attempt([&] {
        Work work{limits, stop};
        work.charge();
        const auto& a = step.action;
        const auto size = checked(history_dimension(m, a.parent));
        if (!a.candidate || !a.candidate->matches_model(m) || step.next.owner != a.parent ||
            a.flow.value.parent != a.parent->wake() ||
            a.flow.value.candidate != a.candidate->wake() || !a.candidate->wake()->shifted_window())
            throw Code::StaleGeneration;
        const auto& chart = m.plate.trial.chart;
        const auto& free = chart.data().free_columns;
        const auto& plate = a.structure.derivative;
        const auto& force = plate.balance.dual.free_force;
        const auto gamma = a.parent->wake()->circulation();
        const auto old = a.parent->wake()->rows();
        const auto rows = a.candidate->wake()->rows();
        if (plate.endpoint.id != chart.data().id || force.size() != free.size() ||
            a.derivative_width.size() != free.size() || plate.kinematic.size() != free.size() ||
            a.flow.rows.size() != gamma.size() || step.next.circulation.size() != gamma.size() ||
            old.size() != rows.size() || a.flow.transport.size() != rows.size() ||
            step.next.material.size() != rows.size())
            throw Code::StaleGeneration;
        // history_dimension already checked the larger layout including
        // both times and every released strength.
        const auto n = 6 * free.size() + gamma.size() + 3 * rows.size();
        if (n > limits.rows)
            throw Code::ResourceExceeded;
        storage<HistoryResidual>(work, n, 2);
        std::vector<HistoryResidual> result;
        result.reserve(n);
        auto put = [&](std::size_t slot, Kind kind, const Q& value, const Q& radius) {
            if (slot >= size || (!result.empty() && slot <= result.back().output))
                throw Code::StaleGeneration;
            if (radius < 0)
                throw Code::PrecisionUnresolved;
            work.check(value);
            work.check(radius);
            work.check(abs(value) + radius);
            result.push_back({slot, kind, value, radius});
        };
        auto enclosed = [&](std::size_t slot, Kind kind, const flow::P1Enclosure& e) {
            const auto [value, radius] = grid::read(e);
            put(slot, kind, value, radius);
        };
        for (std::size_t i = 0; i < free.size(); ++i)
            for (unsigned axis = 0; axis < 3; ++axis)
                put(3 * i + axis, Kind::BalanceN, force[i][axis], a.derivative_width[i][axis]);
        // BDF2 eliminates the free velocity algebraically. Every free
        // kinematic row must still vanish exactly in the original check.
        for (const auto& k : plate.kinematic) {
            work.charge();
            if (k != PgTriple{})
                throw Failure(Code::PrecisionUnresolved, "j1.history.kinematic");
        }
        for (std::size_t i = 0; i < free.size(); ++i)
            for (unsigned axis = 0; axis < 3; ++axis)
                put(3 * (free.size() + i) + axis, Kind::KinematicSpeed, plate.kinematic[i][axis],
                    0);
        const auto bound = 12 * free.size();
        for (std::size_t i = 0; i < gamma.size(); ++i) {
            const auto& r = a.flow.rows[i].equation;
            if (r.face != gamma[i].face || r.face != step.next.circulation[i].face)
                throw Code::StaleGeneration;
            enclosed(bound + i, Kind::NormalSpeed, r.residual);
        }
        const auto material = bound + 2 * gamma.size();
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& r = rows[i];
            const auto& dr = a.flow.transport[i];
            if (r.id != dr.id || old[i].id != step.next.material[i].id ||
                r.id.point != old[i].id.point || r.id.epoch.value != old[i].id.epoch.value + 1)
                throw Code::StaleGeneration;
            if (r.stencil != flow::Stencil::Birth && r.stencil != flow::Stencil::Bdf2)
                throw Code::Unsupported;
            const auto kind =
                r.stencil == flow::Stencil::Birth ? Kind::BirthDistance : Kind::Bdf2Speed;
            for (unsigned axis = 0; axis < 3; ++axis)
                enclosed(material + 6 * i + axis, kind, dr.residual[axis]);
        }
        return result;
    });
}
} // namespace uvlas::coupled::j1
