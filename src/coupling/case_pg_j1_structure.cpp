#include "case_pg_j1_structure.hpp"

#include "case_component_precision_private.hpp"
#include "case_flow_series_private.hpp"
#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "pg_aero_attachment.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::coupling::detail {
namespace {
namespace a = aero::detail;
namespace p = a::p1;
namespace s = io::schema;
using enum core::FailureCode;
using case_pg_intervals::rational;
using enclosed_linear::reject;
constexpr auto operation = core::Operation::EvaluateStep;
constexpr std::size_t axes = 3;

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

p::Interval interval(const structure::PgMaterialEnclosure& value, std::uint64_t maximum_bits,
                     p::Work& work) {
    const auto lo = rational(value.lower, maximum_bits, work);
    const auto hi = value.lower == value.upper ? lo : rational(value.upper, maximum_bits, work);
    if (p::compare(lo.lower, hi.upper) > 0)
        reject(InvalidInput);
    return {lo.lower, hi.upper};
}
using GravityVector = std::array<p::Interval, axes>;

struct GravityAtStart {
    GravityVector acceleration{};
    bool declared = false;
    std::uint64_t curve_steps{};
};

GravityAtStart gravity_at(const io::SiCase& source, numerics::PatchId shell,
                          CaseUniformFlowQuery time, bool pressure_present,
                          const CasePgJ1ShellForceLimits& limits, a::UniformFlowWorkspace& curves,
                          core::ResourcePlan& plan, p::Work& work) {
    const auto root = take(take(source.source_case()).get().root());
    const auto model = root.model.record();
    const auto analysis = root.analysis.record();
    const auto* transient = std::get_if<s::AnalysisTransient>(&analysis);
    if (transient == nullptr)
        reject(Unsupported);
    GravityAtStart result;
    auto curve_limits = limits.gravity_curve;
    const auto account = [&](std::uint64_t amount) {
        if (amount > curve_limits.flow.arithmetic.steps)
            reject(ResourceExceeded);
        curve_limits.flow.arithmetic.steps -= amount;
        result.curve_steps += amount;
    };
    const auto add_list = [&](const auto& list) {
        for (core::Index i = 0; std::cmp_less(i, list.size()); ++i) {
            work.step();
            const auto entry = take(list.at(i)).record();
            if (!pressure_present && std::holds_alternative<s::LoadPressure>(entry))
                reject(Unsupported);
            const auto* gravity = std::get_if<s::LoadGravity>(&entry);
            if (gravity == nullptr)
                continue;
            result.declared = true;
            const auto series = take(case_flow_detail::prepare_acceleration_series(
                source, gravity->acceleration, time.stamp, curves, curve_limits, plan,
                limits.volume.cancellation));
            account(series.uniform().used_steps());
            const auto value = take(evaluate_case_uniform_flow(
                series, series, time, curves, curve_limits.flow, plan, limits.volume.cancellation));
            account(value.used_steps);
            for (std::size_t axis = 0; axis < axes; ++axis) {
                result.acceleration[axis] =
                    p::add(result.acceleration[axis],
                           case_components::rational(take(value.jet.velocity(axis)),
                                                     limits.projection.maximum_rational_bits, work),
                           work);
            }
        }
    };
    const auto matches = [&](const s::Target& target) {
        const auto kind = target.kind.selected();
        return kind == decltype(kind)::ItemShell && target.id.unsigned_value() == shell.value();
    };
    bool found = false;
    for (core::Index i = 0; std::cmp_less(i, model.shells.size()); ++i) {
        work.step();
        const auto entry = take(model.shells.at(i)).record();
        if (entry.id.unsigned_value() == shell.value()) {
            add_list(entry.loads);
            found = true;
            break;
        }
    }
    if (!found)
        reject(StaleGeneration);
    add_list(transient->loads);
    if (result.declared) {
        for (core::Index i = 0; std::cmp_less(i, model.masses.size()); ++i) {
            work.step();
            const auto mass = take(model.masses.at(i)).record();
            const auto affects_shell = [&](const auto& entry) {
                const auto owns = [&](const auto& ledger) {
                    return matches(ledger.owner.record());
                };
                return matches(entry.target.record().target.record()) ||
                       std::visit(owns, entry.ledger.record());
            };
            if (std::visit(affects_shell, mass))
                reject(Unsupported);
        }
    }
    return result;
}

p::Interval translated_mass(J1Enclosures lower, std::span<const p::Interval> translation,
                            std::size_t row, p::Work& work) {
    p::Interval result{};
    for (std::size_t col = 0; col < translation.size(); ++col) {
        const auto outer = std::max(row, col), inner = std::min(row, col);
        const auto* entry = lower.value(outer * (outer + 1) / 2 + inner);
        if (entry == nullptr)
            reject(InvalidInput);
        const auto coefficient = enclosed_linear::physical_enclosure(*entry, work);
        result = p::add(result, p::multiply(coefficient, translation[col], work), work);
    }
    return result;
}
} // namespace

core::Result<CasePgJ1ShellForce> evaluate_case_pg_j1_shell_force(
    const io::SiCase& source, const CasePgMaterialPatch& bound,
    const case_clock_detail::Grid& clock, const PgAeroTrial& trial, const CasePgShellVolume& volume,
    const CasePgJ1Mass& mass, const CasePgLateralTractionRule& rule,
    std::optional<CasePgJ1PressureRule> pressure_rule, const CasePgJ1ShellForceLimits& limits,
    a::UniformFlowWorkspace& curves, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<CasePgJ1ShellForce> {
            try {
                p::Work work{0, limits.projection.maximum_interval_steps,
                             limits.volume.cancellation};
                work.step();
                if (!a::p1_environment_supported())
                    reject(PrecisionUnsupported);
                const auto info = take(bound.patch().info());
                if (mass.patch() != info.identity || mass.shell() != bound.shell() ||
                    !io::detail::same_identity(mass.source(), bound.source()))
                    reject(StaleGeneration);
                std::optional<CasePgPressureForce> pressure;
                if (pressure_rule)
                    pressure.emplace(take(evaluate_case_pg_startup_pressure(
                        source, bound, clock, trial, pressure_rule->points, std::nullopt,
                        pressure_rule->limits, plan)));
                auto traction = take(CasePgLateralTraction::evaluate_startup(
                    source, bound, clock, trial, rule, limits.traction, limits.side, plan));
                const auto gravity =
                    gravity_at(source, bound.shell(), take(trial.known_flow_time()),
                               pressure_rule.has_value(), limits, curves, plan, work);
                auto elastic = take(
                    volume.elastic_from_trial(bound, trial, limits.elastic, limits.volume, plan));
                auto remaining = limits.volume;
                if (elastic.work.scalar_operations > remaining.maximum_scalar_operations ||
                    elastic.work.partition_visits > remaining.maximum_partition_visits)
                    reject(ResourceExceeded);
                remaining.maximum_scalar_operations -= elastic.work.scalar_operations;
                remaining.maximum_partition_visits -= elastic.work.partition_visits;
                auto viscous = take(volume.viscous_from_trial(source, bound, trial, limits.viscous,
                                                              remaining, plan));
                if (traction.patch != info.identity || elastic.patch != info.identity ||
                    viscous.patch != info.identity)
                    reject(StaleGeneration);
                const auto applied = traction.newtons.values();
                const auto internal = elastic.internal_force_newtons.values();
                const auto damping = viscous.internal_force_newtons.values();
                if (!std::cmp_equal(info.basis.rank, applied.size()) ||
                    internal.size() != applied.size() || damping.size() != applied.size())
                    reject(InvalidInput);
                constexpr auto ceiling =
                    static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
                if (applied.size() > ceiling / axes)
                    reject(ResourceExceeded);
                auto force = take(plan.allocate<std::optional<a::ScaledEnclosure>>(
                    static_cast<core::Index>(axes * applied.size()), operation));
                if (pressure &&
                    (pressure->patch != info.identity || pressure->newtons.size() != force.size()))
                    reject(InvalidInput);
                const auto bits = limits.projection.maximum_rational_bits;
                core::PlannedBuffer<p::Interval> translation;
                if (gravity.declared) {
                    const auto weights = bound.patch().translation();
                    if (weights.size() != applied.size())
                        reject(InvalidInput);
                    translation = take(plan.allocate<p::Interval>(
                        static_cast<core::Index>(weights.size()), operation));
                    for (std::size_t col = 0; col < weights.size(); ++col)
                        translation.values()[col] = rational(weights[col], bits, work);
                }
                const auto lower = mass.matrix().lower;
                a::LocalRootScratch rounding;
                for (std::size_t col = 0; col < applied.size(); ++col) {
                    const auto mass_at_row =
                        translated_mass(lower, translation.values(), col, work);
                    for (std::size_t axis = 0; axis < axes; ++axis) {
                        auto external = p::add(
                            interval(applied[col][axis], bits, work),
                            p::multiply(mass_at_row, gravity.acceleration[axis], work), work);
                        const auto row = axes * col + axis;
                        if (pressure) {
                            const auto& component = pressure->newtons.values()[row];
                            if (!component)
                                reject(InvalidInput);
                            external =
                                p::add(external,
                                       enclosed_linear::physical_enclosure(*component, work), work);
                        }
                        const auto internal_force = interval(internal[col][axis], bits, work);
                        const auto damping_force = interval(damping[col][axis], bits, work);
                        const auto result = p::subtract(
                            external, p::add(internal_force, damping_force, work), work);
                        force.values()[row].emplace(
                            a::enclose_p1_value(result, core::Precision::TwoWord, rounding));
                    }
                }
                work.step();
                auto total = elastic.work;
                total.scalar_operations += viscous.work.scalar_operations;
                total.partition_visits += viscous.work.partition_visits;
                total.allocated_owned_payload_bytes += viscous.work.allocated_owned_payload_bytes;
                return CasePgJ1ShellForce{info.identity,
                                          std::move(force),
                                          total,
                                          traction.call_info,
                                          work.used,
                                          gravity.curve_steps,
                                          pressure ? pressure->reference_work
                                                   : structure::PgReferenceCallInfo{},
                                          pressure ? pressure->interval_steps : 0};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

core::Result<J1InitialRows> CasePgJ1Mass::bind(J1InitialRows rows) const& noexcept {
    if (rows.layout.acceleration != acceleration_ || rows.mass.size() != 0 || rows.cartesian_mass)
        return std::unexpected(core::Failure{InvalidInput, operation});
    rows.cartesian_mass = matrix();
    return rows;
}

core::Result<CasePgJ1Mass> project_case_pg_j1_mass(const CasePgMaterialPatch& bound,
                                                   const CasePgShellMassMatrix& prepared,
                                                   const CasePgJ1StructureProjection& limits,
                                                   core::ResourcePlan& plan,
                                                   const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<CasePgJ1Mass> {
            try {
                p::Work work{0, limits.maximum_interval_steps, stop};
                work.step();
                if (!a::p1_environment_supported())
                    reject(PrecisionUnsupported);
                const auto info = take(bound.patch().info());
                const auto& mass = prepared.assembled();
                if (mass.patch != info.identity || prepared.shell() != bound.shell() ||
                    !io::detail::same_identity(prepared.source(), bound.source()))
                    reject(StaleGeneration);
                if (mass.order == 0 || mass.order != info.basis.rank)
                    reject(InvalidInput);
                constexpr auto ceiling =
                    static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
                if (mass.order > ceiling / axes)
                    reject(ResourceExceeded);
                const auto order = static_cast<core::Index>(mass.order);
                const std::array shape{order, order + 1};
                const auto span_size = take(core::checked_extent_product(shape, operation)) / 2;
                if (!std::cmp_equal(mass.lower_kg.size(), span_size))
                    reject(InvalidInput);
                auto lower =
                    take(plan.allocate<std::optional<a::ScaledEnclosure>>(span_size, operation));
                a::LocalRootScratch rounding;
                for (std::size_t i = 0; i < lower.size(); ++i)
                    lower.values()[i].emplace(a::enclose_p1_value(
                        interval(mass.lower_kg.values()[i], limits.maximum_rational_bits, work),
                        core::Precision::TwoWord, rounding));
                work.step();
                return CasePgJ1Mass{prepared.source(), prepared.shell(), mass.patch,
                                    axes * mass.order, std::move(lower), work.used};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

core::Result<CasePgJ1Mass>
project_case_pg_j1_flat_mass(const CasePgMaterialPatch& bound, const CasePgShellVolume& volume,
                             const structure::PgReferenceLimits& reference,
                             const CasePgJ1StructureProjection& limits,
                             core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<CasePgJ1Mass> {
            try {
                p::Work work{0, limits.maximum_interval_steps, reference.cancellation};
                work.step();
                if (!a::p1_environment_supported())
                    reject(PrecisionUnsupported);
                const auto& patch = bound.patch();
                const auto info = take(patch.info());
                const auto rank = info.basis.rank;
                constexpr auto ceiling =
                    static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
                if (rank == 0 || rank > ceiling / axes)
                    reject(ResourceExceeded);
                const auto bits = limits.maximum_rational_bits;
                const auto defect = rational(
                    take(patch.conditioning().continuous_flat_bound(reference.algebra, plan)), bits,
                    work);
                if (p::compare(defect.upper, p::integer(1).lower) >= 0)
                    reject(RankUnresolved);
                const auto density =
                    rational(take(volume.common_density(bound, reference, plan)), bits, work);
                const auto* basis = take(patch.conditioning().reference_basis());
                const auto length = rational(take(basis->frame()).length_metres, bits, work);
                // The certificate integrates dV / L_ref³.
                const auto length_cubed =
                    p::multiply(p::multiply(length, length, work), length, work);
                const auto scale = p::multiply(density, length_cubed, work);
                const auto radius = p::multiply(scale, defect, work);
                const p::Interval off_diagonal{p::negate(radius, work).lower, radius.upper};
                const p::Interval diagonal{p::subtract(scale, radius, work).lower,
                                           p::add(scale, radius, work).upper};
                a::LocalRootScratch rounding;
                const auto on = a::enclose_p1_value(diagonal, core::Precision::TwoWord, rounding);
                const auto off =
                    a::enclose_p1_value(off_diagonal, core::Precision::TwoWord, rounding);
                const auto extent = static_cast<core::Index>(rank);
                const std::array shape{extent, extent + 1};
                const auto entries = take(core::checked_extent_product(shape, operation)) / 2;
                auto lower =
                    take(plan.allocate<std::optional<a::ScaledEnclosure>>(entries, operation));
                std::size_t index = 0;
                for (std::size_t row = 0; row < rank; ++row) {
                    for (std::size_t column = 0; column <= row; ++column) {
                        work.step();
                        lower.values()[index++].emplace(row == column ? on : off);
                    }
                }
                return CasePgJ1Mass{bound.source(), bound.shell(),    info.identity,
                                    axes * rank,    std::move(lower), work.used};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

} // namespace uvlas::coupling::detail
