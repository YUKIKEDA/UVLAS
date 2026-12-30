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
void validate(const shell::PlateTrial& trial, const EquilibriumState& eq, std::uint64_t next) {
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
FixedAgeRates age_rates(const transfer::Prepared& wing, const aero::detail::RetainedRows& flow,
                        const Conditions& a, const Limits& limits, grid::Work& work) {
    const std::size_t width = static_cast<std::size_t>(a.spanwise) + 1;
    const auto points = wing.contact->topology().input().points;
    const auto start = width * a.chordwise;
    namespace ad = aero::detail;
    const auto& top = wing.contact->topology();
    const auto faces = top.input().faces;
    const std::size_t bound = flow.rows.size();
    if (points.size() > limits.bytes / (sizeof(ad::Motion) + sizeof(PgTriple)) ||
        faces.size() > (limits.bytes - points.size() * (sizeof(ad::Motion) + sizeof(PgTriple))) /
                           (sizeof(ad::FaceTrace) + sizeof(ad::Strength)))
        throw Failure(Code::ResourceExceeded, "j1.age.bytes");
    FixedAgeRates out{};
    out.free_conversion = 4 * wing.error.metres / a.step;
    out.velocity.resize(points.size() - start);
    out.traces.reserve(faces.size());
    out.strengths.reserve(faces.size());
    out.motions.reserve(points.size());
    if (bound != static_cast<std::size_t>(a.chordwise) * a.spanwise ||
        faces.size() - bound != static_cast<std::size_t>(a.intervals) * a.spanwise)
        throw Failure(Code::StaleGeneration, "j1.age.count");
    for (std::size_t i = 0; i < bound; ++i) {
        work.tick();
        const auto& row = flow.rows[i];
        if (row.station.face.value != i || faces[i].id != row.station.face)
            throw Failure(Code::StaleGeneration, "j1.age.face");
        out.traces.push_back({row.station.face, ad::BoundColumn{{{i}, 1}}});
        out.strengths.push_back({{i}, {{row.circulation, 0}, {}}, {}});
    }
    // The structured mesh places the bound TE faces last, then one
    // spanwise block per age. Resolve transfer signs from topology.
    std::vector<int> signs(a.spanwise);
    for (const auto& t : top.trailing()) {
        work.tick();
        const auto i = t.bound_face.value;
        if (i >= bound || i < bound - a.spanwise || signs[i - (bound - a.spanwise)])
            throw Failure(Code::StaleGeneration, "j1.age.edge");
        signs[i - (bound - a.spanwise)] = t.transfer;
    }
    for (std::size_t i = bound; i < faces.size(); ++i) {
        work.tick();
        const auto band = (i - bound) % a.spanwise;
        const auto owner = bound - a.spanwise + band;
        const auto* wake = std::get_if<aero::Wake>(&faces[i].role);
        if (!wake || wake->band.value != band || !signs[band] || faces[i].id.value != i)
            throw Failure(Code::StaleGeneration, "j1.age.band");
        const ad::SignedStrength front{{i - a.spanwise}, i - bound < a.spanwise ? signs[band] : 1};
        out.traces.push_back({faces[i].id, ad::WakeColumns{front, {{i}, 1}}});
        out.strengths.push_back({{i}, {{signs[band] * flow.rows[owner].circulation, 0}, {}}, {}});
    }
    const auto exact = [](numeric::WordPair x) -> Rational {
        return Rational(x.hi) + Rational(x.lo);
    };
    const auto motion = wing.kinematics->motion();
    for (std::size_t index = 0; index < start + width; ++index) {
        aero::Position packed{};
        for (unsigned k = 0; k < 3; ++k) {
            work.tick();
            Rational attached;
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
            packed[k] = grid::pack(attached, out.speed_conversion, limits.conversion.speed);
            if (index < start)
                continue;
            const auto j = index - start;
            out.velocity[j][k] = attached;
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
        out.motions.push_back({points[index].id, packed});
    }
    for (std::size_t index = start + width; index < points.size(); ++index) {
        work.tick();
        aero::Position packed{};
        for (unsigned k = 0; k < 3; ++k)
            packed[k] = grid::pack(out.velocity[index - start][k], out.speed_conversion,
                                   limits.conversion.speed);
        out.motions.push_back({points[index].id, packed});
    }
    return out;
}
numeric::Result<InheritedFlow>
inherit_impl(const shell::PlateTrial& trial, const EquilibriumState& eq, std::uint64_t next,
             std::span<const PgPatchIncrement> fields, std::span<const PgInitialPoint> points,
             const Limits& limits, const std::stop_token& stop, Inheritance source) noexcept try {
    grid::Work work{limits.actions, stop};
    work.tick();
    if (source != Inheritance::FixedAge && source != Inheritance::Material)
        throw Code::InvalidInput;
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
    if (source == Inheritance::FixedAge && a.intervals >= 2)
        rates = age_rates(wing, rows, a, limits, work);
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
} // namespace
numeric::Result<InheritedFlow>
inherit_prescribed(const shell::PlateTrial& trial, const Equilibrium& eq, std::uint64_t next,
                   std::span<const PgPatchIncrement> fields, std::span<const PgInitialPoint> points,
                   const Limits& limits, const std::stop_token& stop, Inheritance source) noexcept {
    return inherit_impl(trial, eq, next, fields, points, limits, stop, source);
}
numeric::Result<InheritedFlow> inherit_free_material(const shell::PlateTrial& trial,
                                                     const FreeEquilibrium& eq, std::uint64_t next,
                                                     std::span<const PgPatchIncrement> fields,
                                                     std::span<const PgInitialPoint> points,
                                                     const Limits& limits,
                                                     const std::stop_token& stop) noexcept try {
    grid::Work work{limits.actions, stop};
    work.tick();
    validate(trial, eq.branch, next);
    const auto& a = eq.branch.conditions;
    const auto parent = eq.branch.solution.wing.geometry->topology().input().points;
    const auto width = std::uint64_t(a.spanwise) + 1;
    if (eq.wake.size() != width * a.intervals || eq.wake.size() > parent.size())
        throw Failure(Code::StaleGeneration, "j1.inherit.free.count");
    const auto sheet = parent.last(eq.wake.size());
    for (std::size_t i = 0; i < sheet.size(); ++i) {
        work.tick();
        if (sheet[i].id != eq.wake[i].id)
            throw Failure(Code::StaleGeneration, "j1.inherit.free.id");
        for (unsigned k = 0; k < 3; ++k)
            if (!same(sheet[i].current[k], eq.wake[i].current[k]))
                throw Failure(Code::StaleGeneration, "j1.inherit.free.point");
    }
    auto remaining = limits;
    remaining.actions = work.remaining;
    return inherit_impl(trial, eq.branch, next, fields, points, remaining, stop,
                        Inheritance::Material);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "j1.inherit.free"));
}
} // namespace uvlas::coupled::j1
