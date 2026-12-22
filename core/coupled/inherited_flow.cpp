#include "coupled/inherited_flow.hpp"

#include "coupled/pg_grid.hpp"

#include <algorithm>
namespace uvlas::coupled::j1 {
namespace {
using numeric::Code;
using numeric::Failure;
using namespace structure;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
bool same(numeric::WordPair a, numeric::WordPair b) {
    return a.hi == b.hi && a.lo == b.lo;
}
void validate(const shell::PlateTrial& trial, const Equilibrium& eq, std::uint64_t next) {
    const auto& a = eq.conditions;
    const auto& wing = eq.solution.wing;
    if (eq.chart != trial.chart.data().id || eq.material.young != trial.material.young ||
        eq.material.poisson != trial.material.poisson || a.key != eq.solution.key ||
        a.key.patch != trial.patch.physical || next <= a.key.trial || !wing.geometry ||
        !wing.mapping || &wing.mapping->topology() != &wing.geometry->topology() ||
        !same(a.core_radius, wing.radius) || a.density != wing.density || !a.intervals ||
        a.step <= 0 || eq.nonpenetration_scale <= 0 || eq.history.empty())
        throw Failure(Code::StaleGeneration, "j1.inherit.parent");
    for (unsigned k = 0; k < 3; ++k)
        if (!same(a.wind[k], wing.wind[k]) || !same(a.origin[k], wing.origin[k]))
            throw Failure(Code::StaleGeneration, "j1.inherit.flow");
}
void qualify(const aero::detail::RetainedRows& flow, const Rational& scale, grid::Work& work) {
    for (const auto& row : flow.rows) {
        work.tick();
        const auto [value, width] = grid::read(row.residual);
        const Rational bound = scale / 100000000000LL;
        if (abs(value) + width <= bound)
            continue;
        Failure f(abs(value) - width > bound ? Code::InvalidInput : Code::PrecisionUnresolved,
                  "j1.inherit.nonpenetration");
        f.id = numeric::PhysicalId{row.station.face.value};
        throw f;
    }
}
FixedAgeRates age_rates(const transfer::Prepared& wing, const Conditions& a, const Limits& limits,
                        grid::Work& work) {
    const std::size_t width = static_cast<std::size_t>(a.spanwise) + 1;
    const auto points = wing.contact->topology().input().points;
    const auto start = width * a.chordwise;
    if (points.size() - start > limits.bytes / sizeof(PgTriple))
        throw Failure(Code::ResourceExceeded, "j1.age.bytes");
    FixedAgeRates out{PgValues(points.size() - start), 4 * wing.error.metres / a.step};
    const auto exact = [](numeric::WordPair x) -> Rational {
        return Rational(x.hi) + Rational(x.lo);
    };
    const auto motion = wing.kinematics->motion();
    for (std::size_t j = 0; j < width; ++j) {
        for (unsigned k = 0; k < 3; ++k) {
            work.tick();
            const auto index = start + j;
            auto& attached = out.velocity[j][k];
            attached = exact(motion.explicit_rate[index][k]);
            const auto row = 3 * index + k;
            for (auto i = motion.offsets[row]; i < motion.offsets[row + 1]; ++i) {
                work.tick();
                const auto& entry = motion.jacobian[static_cast<std::size_t>(i)];
                if (entry.column.value >= motion.dofs.size() ||
                    motion.dofs[entry.column.value].id != entry.column)
                    throw Failure(Code::StaleGeneration, "j1.age.column");
                attached +=
                    exact(entry.coefficient) * exact(motion.dofs[entry.column.value].velocity);
            }
            auto x = [&](std::size_t r) { return exact(points[index + width * r].current[k]); };
            for (std::size_t r = 1; r <= a.intervals; ++r) {
                work.tick();
                Rational numerator;
                if (r == 1)
                    numerator = x(2) - x(0);
                else
                    numerator = 3 * x(r) - 4 * x(r - 1) + x(r - 2);
                out.velocity[width * r + j][k] = a.transport[k] - numerator / (2 * a.step);
            }
        }
    }
    return out;
}
} // namespace
numeric::Result<InheritedFlow>
inherit_prescribed(const shell::PlateTrial& trial, const Equilibrium& eq, std::uint64_t next,
                   std::span<const PgPatchIncrement> fields, std::span<const PgInitialPoint> points,
                   const Limits& limits, const std::stop_token& stop) noexcept try {
    grid::Work work{limits.actions, stop};
    work.tick();
    validate(trial, eq, next);
    const auto& old = eq.solution.wing;
    const auto& chart = trial.chart;
    if (eq.free.size() != chart.data().free_columns.size())
        throw Failure(Code::StaleGeneration, "j1.inherit.size");
    const PgChartInput r{eq.chart, eq.free};
    if (take(chart.position(r, limits.plate.chart, stop)) != eq.solution.position)
        throw Failure(Code::StaleGeneration, "j1.inherit.position");
    const PgValues zero(eq.free.size());
    auto state = take(checked_initial(chart, r, {eq.chart, zero}, std::array{trial.patch}, fields,
                                      points, limits.plate.chart, stop));
    auto a = eq.conditions;
    a.key.trial = next;
    const auto mesh = grid::build(
        trial.patch, {a.key, a.chordwise, a.spanwise}, a.intervals,
        {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact}, work);
    const auto prior = old.geometry->topology().input();
    if (prior.points.size() != mesh.points.size() || prior.faces.size() != mesh.faces.size() ||
        !std::ranges::equal(prior.trailing, mesh.trailing))
        throw Failure(Code::StaleGeneration, "j1.inherit.mesh");
    // Supply the original sheet itself. prepare updates only the bound nodes
    // (including shared TE vertices), retaining all downstream point words.
    auto wing = take(transfer::prepare({a.key, mesh.rows, mesh.sites},
                                       {a.key, state.position, state.velocity, {1}}, prior,
                                       limits.conversion, limits.contact, work.remaining, stop));
    wing.error.metres = std::max(wing.error.metres, eq.solution.conversion.metres);
    if (wing.error.metres > limits.conversion.metres)
        throw Failure(Code::PrecisionUnresolved, "j1.inherit.tail");
    auto rows = take(aero::detail::retained_residual({wing.contact,
                                                      wing.kinematics,
                                                      wing.stations,
                                                      {},
                                                      a.wind,
                                                      a.origin,
                                                      a.core_radius,
                                                      a.density},
                                                     old.rows, limits.wing, stop));
    qualify(rows, eq.nonpenetration_scale, work);
    std::optional<FixedAgeRates> rates;
    if (a.intervals >= 2)
        rates = age_rates(wing, a, limits, work);
    return InheritedFlow{std::move(state), std::move(wing), std::move(rows), std::move(a),
                         std::move(rates)};
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.inherit.alloc"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.inherit.size"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "j1.inherit.input"));
}
} // namespace uvlas::coupled::j1
