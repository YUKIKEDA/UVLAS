#include "coupled/history_comparison.hpp"

#include "coupled/endpoint_radii.hpp"
#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"

#include <cmath>
#include <limits>

namespace uvlas::coupled::j1::comparison_detail {
using namespace structure;
using namespace structure::chart_detail;
namespace flow = aero::detail;
template <class T>
T take(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
numeric::Result<Column> original_column(const TransientModel& m, const TransientInput& x,
                                        const TransientLimits& limits, std::size_t index,
                                        TransientPoint& fixed,
                                        const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.plate.integration, stop};
        work.charge();
        // Validate dimensions in the larger, two-frame history layout first.
        (void)take(history_dimension(m, x.parent));
        const auto& chart = m.plate.trial.chart;
        const auto& id = chart.data().id;
        const auto free = chart.data().free_columns.size();
        const auto& wake = *x.parent->wake();
        const auto gamma = wake.circulation();
        const auto bound = 3 * free;
        const auto material = bound + gamma.size();
        if (x.positions.size() != wake.rows().size() || m.plate.step <= 0)
            throw Code::InvalidInput;
        const auto n = material + 3 * x.positions.size();
        if (index >= n)
            throw Code::InvalidInput;
        if (n > limits.plate.integration.rows)
            throw Code::ResourceExceeded;
        const auto total = chart.equations().data().columns;
        storage<PgTriple>(work, 2 * free + total, 3);
        storage<flow::CirculationVariation>(work, gamma.size());
        storage<flow::MaterialPosition>(work, x.positions.size());
        storage<numeric::ComparisonEntry>(work, n, 2);
        PgValues position(free), velocity(free), load(total);
        if (index < bound) {
            position[index / 3][index % 3] = 1;
            velocity[index / 3][index % 3] = 3 / (2 * m.plate.step);
        }
        std::vector<flow::CirculationVariation> circulation;
        circulation.reserve(gamma.size());
        for (const auto& g : gamma)
            circulation.push_back({g.face, {index == bound + circulation.size() ? 1. : 0., 0.}});
        std::vector<flow::MaterialPosition> points;
        points.reserve(x.positions.size());
        for (const auto& p : x.positions)
            points.push_back({p.id, {}});
        if (index >= material)
            points[(index - material) / 3].position[(index - material) % 3].hi = 1;
        const TransientDirection d{x.parent, x.key, {{id, position}, {id, velocity}, {id, load}},
                                   points,   {},    {}};
        auto a = take(transient_action(m, x, d, limits, stop, &fixed, nullptr,
                                       flow::FixedAge{wake.material_epoch().value},
                                       std::span<const flow::CirculationVariation>(circulation)));
        const auto& plate = a.structure.derivative;
        const auto& force = plate.balance.dual.free_force;
        if (force.size() != free || a.derivative_width.size() != free ||
            plate.kinematic.size() != free || a.flow.rows.size() != gamma.size() ||
            a.flow.transport.size() != points.size())
            throw Code::StaleGeneration;
        std::vector<numeric::ComparisonEntry> rows;
        rows.reserve(n);
        for (std::size_t i = 0; i < free; ++i) {
            work.charge();
            if (plate.kinematic[i] != PgTriple{})
                throw Failure(Code::PrecisionUnresolved, "j1.column.kinematic");
            for (unsigned k = 0; k < 3; ++k)
                rows.push_back({force[i][k], a.derivative_width[i][k]});
        }
        auto put = [&](const flow::P1Enclosure& equation) {
            work.charge();
            auto [v, r] = grid::read(equation);
            rows.push_back({std::move(v), std::move(r)});
        };
        for (std::size_t i = 0; i < gamma.size(); ++i) {
            const auto& eq = a.flow.rows[i].equation;
            if (eq.face != gamma[i].face)
                throw Code::StaleGeneration;
            put(eq.residual);
        }
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto& transport = a.flow.transport[i];
            if (transport.id != points[i].id)
                throw Code::StaleGeneration;
            for (const auto& eq : transport.residual)
                put(eq);
        }
        return Column{std::move(a), std::move(rows)};
    });
}
} // namespace uvlas::coupled::j1::comparison_detail

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::chart_detail;
using comparison_detail::take;
using Entry = numeric::ComparisonEntry;
using Widths = std::vector<Rational>;
// Material vertices are the first sites. Contract the actual free column
// BEFORE taking magnitudes, including all constrained coefficients.
Widths projected_shapes(const TransientModel& model, const TransientInput& x,
                        const TransientLimits& e, Work& work) {
    const auto& trial = model.plate.trial;
    const auto& chart = trial.chart;
    auto g = model.grid;
    g.key = x.key;
    grid::Work visits{e.mapping.actions, work.stop};
    auto mesh = grid::build(trial.patch, g, 0, e.mapping, visits);
    const auto n = chart.data().free_columns.size(), vertices = mesh.points.size();
    if (!vertices || n > work.cap.nonzeros / vertices)
        throw Code::ResourceExceeded;
    storage<Rational>(work, n * vertices, 1);
    storage<PgTriple>(work, n, 3);
    PgValues unit(n);
    Widths result(n * vertices);
    for (std::size_t k = 0; k < n; ++k) {
        unit[k] = {1, 1, 1};
        const auto column = take(chart.tangent({chart.data().id, unit}, e.plate.chart, work.stop));
        unit[k] = {};
        if (column.size() != mesh.rows.columns)
            throw Code::StaleGeneration;
        for (std::size_t i = 0; i < vertices; ++i) {
            if (mesh.sites.at(i).kind != transfer::Kind::Vertex || mesh.sites[i].id != i ||
                mesh.rows.geometry.at(i).g != 1)
                throw Code::Unsupported;
            Rational value{};
            for (std::size_t j = 0; j < column.size(); ++j) {
                work.charge();
                if (column[j][0] != column[j][1] || column[j][0] != column[j][2])
                    throw Code::Unsupported;
                const auto& shape = mesh.rows.shapes.at(i * column.size() + j).value;
                value += (shape.a + shape.b) * column[j][0];
            }
            work.check(value);
            result[k * vertices + i] = abs(value);
        }
    }
    return result;
}
double outward(const Q& value) {
    auto d = value.convert_to<double>();
    if (value < 0 || !std::isfinite(d))
        throw Code::PrecisionUnresolved;
    if (Q(d) < value)
        d = std::nextafter(d, std::numeric_limits<double>::infinity());
    if (!std::isfinite(d) || Q(d) < value)
        throw Code::PrecisionUnresolved;
    return d;
}
EndpointLoad widen(const TransientModel& model, const TransientInput& x, const TransientLimits& e,
                   const TransientAction& a, std::span<const aero::Position> material,
                   const StepVariation* history, const Widths& shape, std::vector<Entry>& entries,
                   Work& work, const numeric::ExecutionBudget* clock) {
    const auto& trial = model.plate.trial;
    auto g = model.grid;
    g.key = x.key;
    const auto& p = a.structure.value;
    const auto& d = a.structure.derivative;
    const auto measured = take(mapping::measured_wing(
        trial.patch, g, {x.key, p.position, p.endpoint.velocity, {1}},
        {x.key, d.position, d.endpoint.velocity, {1}}, e.mapping, work.stop));
    const auto r = take(mapping::endpoint_radii(
        model, x, e, measured, a.flow, material, history,
        {work.cap.rows, work.cap.integer_bits, work.cap.actions - work.actions}, work.stop, clock));
    work.charge(r.actions);
    const auto n = trial.chart.data().free_columns.size(), v = r.vertex_force.size();
    if (!v || shape.size() % v || shape.size() / v != n || r.transport.size() != material.size() ||
        r.normal_speed.size() != a.flow.rows.size())
        throw Code::StaleGeneration;
    std::size_t row = 0;
    auto add_width = [&](const Q& w) {
        work.check(w);
        if (w < 0)
            throw Code::PrecisionUnresolved;
        auto& entry = entries.at(row++);
        entry.radius += w;
        work.check(entry.radius);
    };
    for (std::size_t k = 0; k < n; ++k) {
        Q radius{};
        for (std::size_t i = 0; i < v; ++i) {
            work.charge();
            radius += shape[k * v + i] * r.vertex_force[i];
        }
        for (unsigned i = 0; i < 3; ++i)
            add_width(radius);
    }
    for (const auto& w : r.normal_speed)
        add_width(w);
    for (const auto& w : r.transport)
        for (unsigned axis = 0; axis < 3; ++axis)
            add_width(w);
    if (row != entries.size())
        throw Code::StaleGeneration;
    Q force{};
    for (const auto& w : r.vertex_force)
        force += w;
    EndpointLoad load{x.key, a.flow.value.origin, {}, {}, {}};
    for (unsigned j = 0; j < 6; ++j) {
        work.charge();
        load.local[j] = j < 3 ? a.flow.force[j] : a.flow.moment[j - 3];
        load.mapping[j] = outward(j < 3 ? force : r.moment);
    }
    return load;
}
} // namespace
numeric::Result<void> HistoryComparison::admit(numeric::EigenStamp live,
                                               numeric::ComparisonLimits budget,
                                               const TransientModel& model,
                                               const TransientInput& x) const noexcept {
    if (live != stamp_ || &model != &model_ || &x != &endpoint_ || !x.parent ||
        parent_ != x.parent || x.key.model != live.model || x.key.trial != live.trial ||
        x.key.generation != live.generation)
        return std::unexpected(Failure(Code::StaleGeneration, "history.comparison"));
    // Check the larger history layout before computing the condensed size.
    if (const auto valid = history_dimension(model, x.parent); !valid)
        return std::unexpected(valid.error());
    const auto& wake = *x.parent->wake();
    const auto n = 3 * model.plate.trial.chart.data().free_columns.size() +
                   wake.circulation().size() + 3 * wake.rows().size();
    const auto plan = numeric::comparison_plan(n);
    if (!plan)
        return std::unexpected(plan.error());
    // Reserve a complete verification even when the inverse can be reused.
    if (n > budget.bytes / sizeof(std::array<double, 6>))
        return std::unexpected(Failure(Code::ResourceExceeded, "history.comparison.loads"));
    budget.bytes -= n * sizeof(std::array<double, 6>);
    if (n > budget.order || !budget.input_bits || plan->preparation_bytes > budget.bytes ||
        plan->bound_bytes > budget.bytes || plan->bound_actions > budget.actions ||
        plan->preparation_actions > budget.actions - plan->bound_actions)
        return std::unexpected(Failure(Code::ResourceExceeded, "history.comparison.plan"));
    return {};
}
numeric::Result<HistoryComparison::Bound> HistoryComparison::bound(
    numeric::ComparisonLimits budget, const TransientModel& model, const TransientInput& x,
    const TransientLimits& e, const StepVariation& history, const StepLinearization& step,
    const std::stop_token& stop, const numeric::ExecutionBudget* clock) noexcept {
    if (busy_.test_and_set())
        return std::unexpected(
            numeric::Failure(numeric::Code::InvalidInput, "history.comparison.busy"));
    struct Release {
        std::atomic_flag& busy;
        ~Release() {
            busy.clear();
        }
    } release{busy_};
    return attempt([&] {
        Work work{e.plate.integration, stop};
        const auto inspect = [&] {
            work.charge();
            if (clock)
                (void)take(clock->inspect(stop));
        };
        inspect();
        if (!x.parent || x.parent != history.owner || step.action.parent != x.parent ||
            step.action.aerodynamic.key != x.key || x.key.model != stamp_.model ||
            x.key.trial != stamp_.trial || x.key.generation != stamp_.generation ||
            parent_ != x.parent || &model != &model_ || &x != &endpoint_)
            throw Failure(Code::StaleGeneration, "history.comparison");
        const auto local = take(history_residuals(model, step, e.plate.integration, stop));
        const auto free = model.plate.trial.chart.data().free_columns.size();
        const auto n = local.size() - 3 * free;
        if (!n || n > budget.order || n > work.cap.nonzeros / n)
            throw Failure(Code::ResourceExceeded, "history.comparison.order");
        storage<Entry>(work, n, 2);
        storage<aero::Position>(work, x.positions.size());
        std::vector<Entry> residual;
        residual.reserve(n);
        for (const auto& row : local)
            if (row.equation != HistoryEquation::KinematicSpeed)
                residual.push_back({row.center, row.radius});
        if (residual.size() != n)
            throw Code::StaleGeneration;
        std::vector<aero::Position> material;
        material.reserve(x.positions.size());
        for (const auto& point : step.next.material)
            material.push_back(point.position);
        const auto shape = projected_shapes(model, x, e, work);
        auto load =
            widen(model, x, e, step.action, material, &history, shape, residual, work, clock);
        using Sensitivity = std::array<double, 6>;
        if (n > budget.bytes / sizeof(Sensitivity))
            throw Code::ResourceExceeded;
        budget.bytes -= n * sizeof(Sensitivity);
        if (!inverse_) {
            storage<Entry>(work, n, 2);
            auto columns = take(numeric::ComparisonColumns::start(stamp_, n, budget, stop, clock));
            std::vector<Sensitivity> sensitivity(n);
            TransientPoint fixed;
            const auto first = n - 3 * material.size();
            material.assign(material.size(), {});
            for (std::size_t col = 0; col < n; ++col) {
                inspect();
                auto column =
                    take(comparison_detail::original_column(model, x, e, col, fixed, stop));
                if (col >= first)
                    material[(col - first) / 3][(col - first) % 3].hi = 1;
                const auto values = widen(model, x, e, column.action, material, nullptr, shape,
                                          column.rows, work, clock);
                for (unsigned j = 0; j < 6; ++j) {
                    work.charge();
                    const auto [center, width] = grid::read(values.local[j]);
                    sensitivity[col][j] = outward(abs(center) + width + Q(values.mapping[j]));
                }
                if (col >= first)
                    material[(col - first) / 3][(col - first) % 3].hi = 0;
                if (auto appended = columns.append(col, column.rows, stop, clock); !appended)
                    throw appended.error();
            }
            auto prepared = take(std::move(columns).finish(stop, clock));
            if (prepared.preparation_actions() > budget.actions)
                throw Code::ResourceExceeded;
            budget.actions -= prepared.preparation_actions();
            load_columns_ = std::move(sensitivity);
            inverse_.emplace(std::move(prepared));
        }
        inspect();
        auto solved = take(inverse_->bound(stamp_, residual, budget, stop, clock));
        if (solved.absolute.size() != n || load_columns_.size() != n)
            throw Code::StaleGeneration;
        for (unsigned j = 0; j < 6; ++j) {
            Q error{};
            for (std::size_t col = 0; col < n; ++col) {
                work.charge();
                error += Q(load_columns_[col][j]) * solved.absolute[col];
                work.check(error);
            }
            load.solve[j] = outward(error);
        }
        inspect();
        return HistoryComparison::Bound{std::move(solved), std::move(load)};
    });
}
} // namespace uvlas::coupled::j1
