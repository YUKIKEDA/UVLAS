#include "case_pg_bare_j1.hpp"

#include "enclosed_linear_private.hpp"

#include <limits>

namespace uvlas::coupling::detail {
namespace {
namespace a = aero::detail;
namespace p = a::p1;
using enum core::FailureCode;
using enclosed_linear::physical_enclosure;
using enclosed_linear::reject;
constexpr auto operation = core::Operation::EvaluateStep;

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

void qualify_case_scope(const CasePgBareJ1Shell& shell, p::Work& work) {
    namespace schema = io::schema;
    const auto root = take(take(shell.source.source_case()).get().root());
    const auto model = root.model.record();
    const auto mode = root.analysis.record();
    const auto* transient = std::get_if<schema::AnalysisTransient>(&mode);
    // The complete structural block currently contains one Cartesian PG shell.
    if (transient == nullptr || model.shells.size() != 1 || model.beams.size() != 0 ||
        model.joints.size() != 0 || model.masses.size() != 0)
        reject(Unsupported);
    const auto member = take(model.shells.at(0)).record();
    if (member.id.unsigned_value() != shell.patch.shell().value())
        reject(StaleGeneration);
    const auto qualify_loads = [&](const auto& loads) {
        for (core::Index i = 0; std::cmp_less(i, loads.size()); ++i) {
            work.step();
            const auto load = take(loads.at(i)).record();
            if (std::holds_alternative<schema::LoadGravity>(load) ||
                std::holds_alternative<schema::LoadTraction>(load))
                continue;
            if (std::holds_alternative<schema::LoadPressure>(load) && shell.pressure &&
                !shell.pressure->points.empty())
                continue;
            reject(Unsupported);
        }
    };
    qualify_loads(member.loads);
    qualify_loads(transient->loads);
}

CasePgJ1Constraints startup_constraints(const CasePgBareJ1Shell& shell, const PgAeroTrial& trial,
                                        core::ResourcePlan& plan, const std::stop_token& stop) {
    return std::visit(
        [&](const auto& support) {
            using Support = std::remove_cvref_t<decltype(support)>;
            if constexpr (std::is_same_v<Support, CasePgBareJ1Chart>)
                return take(prepare_case_pg_j1_trial_constraints(
                    support.chart, shell.clock, support.sample, trial, shell.constraint_limits,
                    plan, stop));
            else
                return take(prepare_case_pg_j1_trial_constraints(
                    support.support, shell.clock, support.sample, trial, shell.constraint_limits,
                    plan, stop));
        },
        shell.support);
}
} // namespace

core::Result<J1InitialRows> CasePgBareJ1System::rows() const& noexcept {
    J1InitialRows rows{};
    rows.layout = {aero_.acceleration_columns, aero_.bound.faces.size(), 0};
    rows.noncirculatory_load = aero_.noncirculatory_load.values();
    rows.velocity_derivative = aero_.velocity_derivative.values();
    rows.circulation_derivative = aero_.bound.coefficients.values();
    rows.force = force_.values();
    rows.known_derivative = aero_.known_derivative.values();
    const auto with_mass = mass_.bind(rows);
    if (!with_mass)
        return std::unexpected(with_mass.error());
    return support_.bind(*with_mass);
}

core::Result<CasePgBareJ1System>
assemble_case_pg_bare_j1(const CasePgBareJ1Aero& aero, const CasePgBareJ1Shell& shell,
                         CasePgJ1Mass&& mass, std::uint64_t maximum_force_combination_steps,
                         core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<CasePgBareJ1System> {
            try {
                p::Work work{0, maximum_force_combination_steps, stop};
                work.step();

                qualify_case_scope(shell, work);
                auto constraints = startup_constraints(shell, aero.trial, plan, stop);
                auto volume_limits = shell.force_limits.volume;
                auto side_limits = shell.force_limits.side;
                volume_limits.cancellation = stop;
                side_limits.reference.cancellation = stop;
                const CasePgJ1ShellForceLimits force_limits{shell.force_limits.elastic,
                                                            shell.force_limits.viscous,
                                                            volume_limits,
                                                            shell.force_limits.traction,
                                                            side_limits,
                                                            shell.force_limits.gravity_curve,
                                                            shell.force_limits.projection};
                const auto structural_force = [&](std::optional<CasePgJ1PressureRule> pressure) {
                    return take(evaluate_case_pg_j1_shell_force(
                        shell.source, shell.patch, shell.clock, aero.trial, shell.volume, mass,
                        shell.side, pressure, force_limits, shell.load_curves, plan));
                };
                const auto structure = [&] {
                    if (!shell.pressure)
                        return structural_force(std::nullopt);
                    const auto& input = shell.pressure->limits;
                    auto pressure_reference = input.reference;
                    pressure_reference.cancellation = stop;
                    const CasePgPressureLimits pressure_limits{
                        pressure_reference, input.derivative_error, input.force_error_newtons,
                        input.maximum_rational_bits, input.maximum_interval_steps};
                    return structural_force(
                        CasePgJ1PressureRule{shell.pressure->points, pressure_limits});
                }();
                auto aerodynamics = take(aero.trial.bare_material_j1_rows(
                    shell.source, aero.boundary, aero.flow, aero.loads, aero.limits, aero.shared,
                    aero.local, aero.kernel, plan, stop));

                const auto count = aerodynamics.acceleration_columns;
                if (structure.patch != aerodynamics.patch || mass.patch() != aerodynamics.patch ||
                    constraints.acceleration() != count || structure.newtons.size() != count ||
                    aerodynamics.circulatory_force.size() != count)
                    reject(StaleGeneration);
                constexpr auto ceiling =
                    static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
                if (count > ceiling)
                    reject(ResourceExceeded);
                auto force = take(plan.allocate<std::optional<a::ScaledEnclosure>>(
                    static_cast<core::Index>(count), operation));
                a::LocalRootScratch rounding;
                for (std::size_t row = 0; row < count; ++row) {
                    const auto& mechanical = structure.newtons.values()[row];
                    const auto& circulation = aerodynamics.circulatory_force.values()[row];
                    if (!mechanical || !circulation)
                        reject(InvalidInput);
                    const auto total = p::add(physical_enclosure(*mechanical, work),
                                              physical_enclosure(*circulation, work), work);
                    force.values()[row].emplace(
                        a::enclose_p1_value(total, core::Precision::TwoWord, rounding));
                }
                const auto startup = take(aero.trial.startup_state());
                if (startup.patch != aerodynamics.patch || startup.position.high.size() != count ||
                    startup.velocity.high.size() != count)
                    reject(StaleGeneration);
                const auto copy = [&](std::span<const double> words) {
                    auto owned = take(
                        plan.allocate<double>(static_cast<core::Index>(words.size()), operation));
                    for (std::size_t i = 0; i < words.size(); ++i) {
                        work.step();
                        owned.values()[i] = words[i];
                    }
                    return owned;
                };
                const auto retain = [&](structure::PgCartesianWords words) {
                    return CasePgBareJ1System::CartesianWords{words.representation,
                                                              copy(words.high), copy(words.low)};
                };
                auto position = retain(startup.position);
                auto velocity = retain(startup.velocity);
                const auto& circulation = take(aero.loads.circulation()).get();
                const auto& gamma = take(circulation.solution()).get();
                const auto faces = aerodynamics.bound.faces.values();
                const auto shape = gamma.values().shape();
                if (shape.columns != 1 || !std::cmp_equal(shape.rows, faces.size()))
                    reject(StaleGeneration);
                auto retained_gamma =
                    take(plan.allocate<CasePgBareJ1Circulation>(shape.rows, operation));
                const auto& words = gamma.values().storage();
                const auto* single = std::get_if<numerics::Binary64<double>>(&words);
                const auto* pair = std::get_if<numerics::TwoWord<double>>(&words);
                if (!single && !pair)
                    reject(PrecisionUnsupported);
                for (std::size_t i = 0; i < faces.size(); ++i) {
                    work.step();
                    if (!faces[i] || *faces[i] != take(circulation.row(i)).face)
                        reject(StaleGeneration);
                    const a::ScalarWords coefficient =
                        single ? a::ScalarWords{a::SingleWord{single->values.values()[i]}}
                               : a::ScalarWords{
                                     a::DoubleWord{pair->hi.values()[i], pair->lo.values()[i]}};
                    retained_gamma.values()[i] = {*faces[i], coefficient};
                }
                auto topology = take(circulation.source());
                work.step();
                return CasePgBareJ1System{std::move(aerodynamics),
                                          std::move(constraints),
                                          std::move(mass),
                                          std::move(force),
                                          std::move(position),
                                          std::move(velocity),
                                          std::move(retained_gamma),
                                          std::move(topology),
                                          aero.boundary.history.parent,
                                          gamma.values().generation(),
                                          gamma.certificate().context(),
                                          work.used};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}
core::Result<CasePgBareJ1State> solve_case_pg_bare_j1(CasePgBareJ1System&& initial,
                                                      const CasePgBareJ1Solve& request,
                                                      core::ResourcePlan& plan,
                                                      const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(core::Failure{Cancelled, operation});
    const auto original = initial.circulation_context();
    const auto supplied = request.scales.context;
    // The matrix, scales and layouts belong to the coupled solve. Its physical
    // trial and wake clock still come from the bound circulation of this start.
    if (supplied.trial != original.trial || supplied.time != original.time ||
        supplied.cache.fingerprint != original.cache.fingerprint ||
        supplied.cache.model != original.cache.model ||
        supplied.cache.geometry != original.cache.geometry ||
        supplied.cache.wake != original.cache.wake ||
        supplied.cache.interval != original.cache.interval)
        return std::unexpected(core::Failure{StaleGeneration, operation});
    const auto rows = initial.rows();
    if (!rows)
        return std::unexpected(rows.error());
    auto result = solve_j1_initial_system(*rows, request.scales, request.precision,
                                          request.algebraic, request.limits, request.original,
                                          request.rhs, request.maximum_interval_steps, plan, stop);
    if (!result)
        return std::unexpected(result.error());
    if (stop.stop_requested())
        return std::unexpected(core::Failure{Cancelled, operation});
    return CasePgBareJ1State{std::move(initial), std::move(*result)};
}
} // namespace uvlas::coupling::detail
