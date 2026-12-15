#include "case_beam_modal.hpp"

#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "numerics/eigen_generalized_two_word.hpp"
#include "structure/pg_rank_storage.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <concepts>

namespace uvlas::coupling::detail {
namespace {
namespace a = aero::detail;
namespace p = a::p1;
namespace eig = numerics::eigen;
namespace linear = numerics::linear;
namespace sd = structure::detail;
namespace en = enclosed_linear;
using core::FailureCode;
using sd::partition_fail;
using sd::partition_take;
constexpr auto operation = core::Operation::ExtractEigen;
constexpr std::size_t extent = 12;

struct Planes {
    Planes(core::Index n, core::ResourcePlan& plan)
        : high(partition_take(numerics::DenseReal::zeroed({n, n, n}, plan, operation))),
          low(partition_take(numerics::DenseReal::zeroed({n, n, n}, plan, operation))) {}

    a::DoubleWord assign(std::size_t i, std::size_t j, std::size_t n, const p::Interval& value,
                         a::LocalRootScratch& scratch) {
        const auto scaled = a::enclose_p1_value(value, core::Precision::TwoWord, scratch);
        const auto words = std::get<a::DoubleWord>(scaled.center());
        const auto word = [&](double x) {
            const auto actual = std::scalbn(x, scaled.exponent());
            if (!std::isfinite(actual) || std::scalbn(actual, -scaled.exponent()) != x)
                partition_fail(FailureCode::PrecisionUnresolved);
            return actual;
        };
        const a::DoubleWord result{word(words.high), word(words.low)};
        high.values()[i * n + j] = high.values()[j * n + i] = result.high;
        low.values()[i * n + j] = low.values()[j * n + i] = result.low;
        return result;
    }
    numerics::PrecisionBuffer<double> finish(core::NumericalGeneration generation) && {
        return partition_take(numerics::PrecisionBuffer<double>::two_word(
            std::move(high), std::move(low), generation));
    }
    numerics::DenseReal high, low;
};

p::Interval positive(double x) {
    const auto value = en::finite_word(x);
    if (p::compare(value.lower, {}) <= 0)
        partition_fail(FailureCode::InvalidInput);
    return value;
}

p::Interval coefficient(std::span<const BeamMassInterval> values, std::size_t i, std::size_t j) {
    return values[i * extent + j];
}
p::Interval coefficient(std::span<const CaseBeamWeldRest::Block> values, std::size_t i,
                        std::size_t j) {
    const auto row = i / 6, col = j / 6;
    if (row > col + 1 || col > row + 1)
        return {};
    const auto block = 3 * std::min(row, col) + (row == col ? 0U : row < col ? 1U : 2U);
    return values[block][6 * (i % 6) + j % 6];
}
p::Interval symmetric(const auto& values, std::size_t i, std::size_t j) {
    const auto forward = coefficient(values, i, j);
    const auto reverse = coefficient(values, j, i);
    const auto less = [](const auto& x, const auto& y) { return p::compare(x, y) < 0; };
    const auto lower = std::max(forward.lower, reverse.lower, less);
    const auto upper = std::min(forward.upper, reverse.upper, less);
    if (less(upper, lower))
        partition_fail(FailureCode::PrecisionUnresolved);
    return {lower, upper};
}

// Only the next node has nonzero coupling with the fixed start, whose
// own displacements and rotations vanish in every modal column.
core::PlannedBuffer<CaseBeamWeldTangent>
recover_clamp(const auto& original, const eig::detail::TwoWordGeneralizedCandidate& candidate,
              core::Index order, p::Work& work, core::ResourcePlan& plan) {
    auto reactions = partition_take(plan.allocate<CaseBeamWeldTangent>(order, operation));
    const auto& lambda = std::get<numerics::TwoWord<double>>(candidate.eigenvalues.storage());
    const auto& basis = std::get<numerics::TwoWord<double>>(candidate.basis.storage());
    const auto retained = [&](const auto& pair, std::size_t i) {
        return en::word_enclosure(a::DoubleWord{pair.hi.values()[i], pair.lo.values()[i]}, work);
    };
    const auto n = reactions.values().size();
    for (std::size_t column = 0; column < n; ++column) {
        const auto value = retained(lambda, column);
        auto& out = reactions.values()[column];
        for (std::size_t j = 0; j < 6; ++j) {
            const auto component = retained(basis, column * n + j);
            for (std::size_t i = 0; i < 6; ++i) {
                const auto k = coefficient(original.stiffness.values(), i, 6 + j);
                const auto m = coefficient(original.mass.values(), i, 6 + j);
                const auto row = p::subtract(k, p::multiply(value, m, work), work);
                auto& entry = i < 3 ? out.force_newtons[i] : out.moment_newton_metres[i - 3];
                entry = p::add(entry, p::multiply(row, component, work), work);
            }
        }
    }
    return reactions;
}

std::array<bool, extent> single_supports(const CaseBeamLoadedInitial& initial) {
    std::array<bool, extent> fixed{};
    for (const auto& row : initial.physical().supports.rows.values()) {
        if (row.endpoint >= 2 || row.component >= 3 || !p::exact_zero(row.position) ||
            !p::exact_zero(row.velocity))
            partition_fail(FailureCode::Unsupported);
        const auto index = 6 * static_cast<std::size_t>(row.endpoint) + row.component;
        if (fixed[index])
            partition_fail(FailureCode::RankUnresolved);
        fixed[index] = true;
        for (std::size_t j = 0; j < extent; ++j) {
            const auto unit = p::integer(j == index ? 1 : 0);
            if (p::compare(row.chart_gradient[j].lower, unit.lower) != 0 ||
                p::compare(row.chart_gradient[j].upper, unit.upper) != 0)
                partition_fail(FailureCode::Unsupported);
        }
    }
    return fixed;
}

std::size_t packed(std::size_t size) {
    return sd::partition_mul(size, sd::partition_add(size, 1)) / 2;
}
void check_attachment(const PgBeamRestAttachment& shell, const CaseBeamCurrentPlacement& tip,
                      const linear::Context& context, p::Work& work) {
    if (shell.context != context || shell.endpoint != tip.target ||
        shell.frame.rotation != tip.ends[1].rotation ||
        shell.frame.origin_metres != tip.ends[1].origin_metres)
        partition_fail(FailureCode::StaleGeneration);
    const auto size = shell.interior_order;
    if (!shell.binding.matches(shell.stiffness, shell.mass, shell.frame, context.cache.matrix) ||
        !size || size % 3 || shell.stiffness.size() != packed(size) ||
        shell.mass.size() != packed(sd::partition_add(size, 6)))
        partition_fail(FailureCode::InvalidInput);
    for (const auto entries : {shell.stiffness, shell.mass, shell.binding.entries()})
        for (const auto& value : entries) {
            work.step();
            if (!p::ordinary_endpoint(value.lower) || !p::ordinary_endpoint(value.upper) ||
                p::compare(value.lower, value.upper) > 0)
                partition_fail(FailureCode::InvalidInput);
        }
}

template <class Spectrum>
core::Result<Spectrum>
solve_rest(const io::SiCase& source, const CaseBeamCurrentPlacement& placement,
           const CaseBeamLoadedInitial* single, std::span<const CaseBeamWeldMember> chain,
           std::span<const core::EvaluationTarget> targets, const auto& build,
           CaseBeamMassGenerations generations, const eig::GeneralizedRequest& request,
           const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
           std::uint64_t interval_steps, core::ResourcePlan& plan,
           const CaseBeamWeldPreload::Data* preload = nullptr,
           const PgBeamRestAttachment* shell = nullptr) noexcept {
    const auto started = std::chrono::steady_clock::now();
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Spectrum> {
            try {
                p::Work work{0, interval_steps, limits.cancellation};
                work.step();
                const auto& context = request.scales.context;
                const auto target = placement.target;
                const auto& schema = partition_take(source.source_case()).get();
                if (!io::detail::same_identity(partition_take(schema.identity()),
                                               placement.source) ||
                    context.cache.fingerprint != target.model ||
                    context.cache.model != target.model_generation ||
                    context.cache.geometry != generations.reference ||
                    context.cache.chart != generations.chart ||
                    context.cache.matrix != target.numerical_generation ||
                    context.cache.precision != generations.precision ||
                    context.trial != target.trial ||
                    context.cache.representation != request.precision.input)
                    partition_fail(FailureCode::StaleGeneration);
                if (geometry.cancellation != limits.cancellation)
                    partition_fail(FailureCode::StaleGeneration);
                const auto resources = partition_take(schema.root()).resources.record();
                if (plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
                    partition_fail(FailureCode::ResourceExceeded);
                if (request.require_physical_coverage)
                    partition_fail(FailureCode::EigenCoverageUnresolved);
                if (!std::holds_alternative<eig::NotRequested>(request.accuracy.backward))
                    partition_fail(FailureCode::Unsupported);
                const auto* retained =
                    std::get_if<linear::RetainedPrecision>(&request.precision.returned);
                if (request.precision.input != core::Precision::TwoWord || !retained ||
                    request.precision.evaluator || !request.precision.required_checks.empty() ||
                    request.measurement != eig::GeneralizedMeasurement::Disabled)
                    partition_fail(FailureCode::PrecisionUnsupported);
                if (retained->generation == context.cache.matrix)
                    partition_fail(FailureCode::StaleGeneration);
                a::LocalRootScratch scratch;
                const auto count = preload ? preload->state.trials.size() : chain.size();
                if (single) {
                    const auto at =
                        case_pg_intervals::rational(single->physical().supports.time.seconds,
                                                    geometry.algebra.maximum_value_bits, work);
                    const auto encoded_time =
                        a::enclose_p1_value(at, core::Precision::Binary64, scratch);
                    const auto time_word = std::get<a::SingleWord>(encoded_time.center()).value;
                    if (context.time != std::scalbn(time_word, encoded_time.exponent()))
                        partition_fail(FailureCode::StaleGeneration);
                } else {
                    if (context.time != 0. || targets.size() != count)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto at = [&](std::size_t index) -> const CaseBeamStepTrial& {
                        if (!preload)
                            return chain[index].trial;
                        const auto& row = preload->state.trials.values()[index];
                        if (!row || row->placement().generations != generations)
                            partition_fail(FailureCode::StaleGeneration);
                        return *row;
                    };
                    for (std::size_t i = 0; i < count; ++i) {
                        work.step();
                        const auto& member = at(i);
                        const auto current = member.trial().target();
                        if (current != targets[i] || current != member.placement().target ||
                            current.model != target.model ||
                            current.model_generation != target.model_generation ||
                            current.numerical_generation != target.numerical_generation ||
                            member.velocity().time.stamp != at(0).velocity().time.stamp)
                            partition_fail(FailureCode::StaleGeneration);
                    }
                }
                constexpr io::SchemaDimension seconds{{0, 0, 1, 0}};
                const auto recipe =
                    partition_take(source.quantity(resources.maximum_wall_seconds)).recipe;
                if (recipe.dimensions.exponents != seconds.exponents || recipe.pi_power != 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto duration =
                    partition_take(io::materialize_rational(recipe, geometry.algebra, plan));
                const auto wall = case_pg_intervals::rational(
                    duration, geometry.algebra.maximum_value_bits, work);
                const auto check_budget = [&] {
                    const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                             std::chrono::steady_clock::now() - started)
                                             .count();
                    const auto elapsed_seconds =
                        p::divide(p::integer(elapsed), p::integer(1'000'000'000), work);
                    if (p::compare(elapsed_seconds.upper, wall.lower) >= 0)
                        partition_fail(FailureCode::ResourceExceeded);
                };
                check_budget();
                const auto fixed =
                    single ? single_supports(*single)
                           : std::array<bool, extent>{true, true, true, true, true, true};
                const auto beam_dimension =
                    single ? extent : sd::partition_mul(6, sd::partition_add(count, 1));
                const auto dimension =
                    sd::partition_add(beam_dimension, shell ? shell->interior_order : 0);
                const auto n = static_cast<std::size_t>(sd::partition_index(
                    dimension - static_cast<std::size_t>(std::ranges::count(fixed, true))));
                const auto order = sd::partition_index(n);
                if (request.limits.maximum_order < 0 || request.limits.maximum_results < 0)
                    partition_fail(FailureCode::InvalidInput);
                if (order > request.limits.maximum_order ||
                    order > request.limits.maximum_results || n > request.limits.actions.forward ||
                    request.limits.actions.attempts == 0)
                    partition_fail(FailureCode::ResourceExceeded);
                if (request.scales.metric.components.size() != n ||
                    request.scales.component_units.size() != n)
                    partition_fail(FailureCode::InvalidInput);
                constexpr linear::UnitDimensions eigenvalue_units{0, 0, -2, 0, 0, 0, 0};
                constexpr linear::UnitDimensions mass_units{2, 1, 0, 0, 0, 0, 0};
                if (request.scales.eigenvalue_units != eigenvalue_units ||
                    request.scales.mass_units != mass_units)
                    partition_fail(FailureCode::InvalidInput);
                const auto m0 = positive(request.scales.mass_scale);
                const auto s_lambda = positive(request.scales.metric.eigenvalue_scale);
                const auto k0 = p::multiply(m0, s_lambda, work);
                for (const auto& metric :
                     {request.accuracy.residual, request.accuracy.normalization,
                      request.accuracy.orthogonality}) {
                    if (!std::isfinite(metric.budget))
                        partition_fail(FailureCode::Nonfinite);
                    if (metric.budget < 0.)
                        partition_fail(FailureCode::InvalidInput);
                }
                if (request.accuracy.residual.budget > 1e-10)
                    partition_fail(FailureCode::InvalidInput);
                if (shell)
                    check_attachment(*shell, chain.back().trial.placement(), context, work);
                auto free = partition_take(plan.allocate<std::size_t>(order, operation));
                auto scale_store = partition_take(plan.allocate<p::Interval>(order, operation));
                auto scales = scale_store.values();
                std::size_t cursor{};
                for (std::size_t i = 0; i < dimension; ++i) {
                    if (i < fixed.size() && fixed[i])
                        continue;
                    const linear::UnitDimensions units{
                        static_cast<std::int8_t>(i >= beam_dimension || i % 6 < 3 ? 1 : 0),
                        0,
                        0,
                        0,
                        0,
                        0,
                        0};
                    if (request.scales.component_units[cursor] != units)
                        partition_fail(FailureCode::InvalidInput);
                    scales[cursor] = positive(request.scales.metric.components[cursor]);
                    free.values()[cursor++] = i;
                }
                auto original = partition_take(build());
                check_budget();
                Planes k{order, plan}, m{order, plan}, scaled_k{order, plan}, scaled_m{order, plan};
                auto kr = partition_take(plan.allocate<double>(order, operation));
                auto mr = partition_take(plan.allocate<double>(order, operation));
                std::ranges::fill(kr.values(), 0.);
                std::ranges::fill(mr.values(), 0.);
                auto scratch_rows = partition_take(plan.allocate<p::Interval>(order, operation));
                const auto pack = [&](const auto& values, Planes& raw, Planes* scaled,
                                      std::span<double> errors, const p::Interval& normalization,
                                      bool inertia, std::span<const BeamMassInterval> entries) {
                    auto radii = scratch_rows.values();
                    std::ranges::fill(radii, p::Interval{});
                    // Shell stiffness has only the homogeneous block. Shell
                    // inertia overlaps the tip and couples it to every interior
                    // coordinate. Only the fixed start is absent from free.
                    const auto first_shell = beam_dimension - (inertia ? 6U : 0U);
                    for (std::size_t i = 0; i < n; ++i) {
                        const auto row = free.values()[i];
                        const auto first = row >= beam_dimension
                                               ? first_shell - 6
                                               : (single || i < 6 ? 0 : 6 * (i / 6 - 1));
                        for (std::size_t j = first; j <= i; ++j) {
                            const auto col = free.values()[j];
                            auto value =
                                row < beam_dimension ? symmetric(values, row, col) : p::Interval{};
                            if (!entries.empty() && col >= first_shell) {
                                const auto index = packed(row - first_shell) + (col - first_shell);
                                value = p::add(value, entries[index], work);
                            }
                            const auto words = raw.assign(i, j, n, value, scratch);
                            const auto error = p::absolute(
                                p::subtract(value, en::word_enclosure(words, work), work));
                            radii[i] = p::add(radii[i], error, work);
                            if (i != j)
                                radii[j] = p::add(radii[j], error, work);
                            if (!scaled)
                                continue;
                            const auto measure = p::multiply(scales[i], scales[j], work);
                            scaled->assign(
                                i, j, n,
                                p::divide(p::multiply(value, measure, work), normalization, work),
                                scratch);
                        }
                    }
                    for (std::size_t i = 0; i < n; ++i)
                        errors[i] = en::outward_word(radii[i].upper);
                };
                pack(original.stiffness.values(), k, &scaled_k, kr.values(), k0, false,
                     shell ? shell->stiffness : std::span<const BeamMassInterval>{});
                pack(original.mass.values(), m, &scaled_m, mr.values(), m0, true,
                     shell ? shell->mass : std::span<const BeamMassInterval>{});
                auto physical_k = std::move(k).finish(context.cache.matrix);
                auto physical_m = std::move(m).finish(context.cache.matrix);
                auto candidate_k = std::move(scaled_k).finish(context.cache.matrix);
                auto candidate_m = std::move(scaled_m).finish(context.cache.matrix);
                const eig::detail::TwoWordMatrixEnclosure certified_k{physical_k, kr.values()};
                const eig::detail::TwoWordMatrixEnclosure certified_m{physical_m, mr.values()};
                check_budget();
                static_cast<void>(partition_take(eig::detail::qualify_two_word_original_mass(
                    certified_m, request.limits.backend_memory, plan)));
                check_budget();
                // Eliminate the plate before the chain. Its mass couples to the tip
                // alone, so the update on the beam side is confined to the tip block.
                const auto coordinates = shell ? eig::detail::CandidateOrder::Reverse
                                               : eig::detail::CandidateOrder::Forward;
                auto candidate = partition_take(eig::detail::generalized_two_word_candidate(
                    candidate_k, candidate_m, request.scales.metric.components,
                    request.scales.metric.eigenvalue_scale, retained->generation,
                    request.limits.backend_memory, plan, coordinates));
                const auto bounds = partition_take(eig::detail::bound_two_word_generalized(
                    certified_k, certified_m, candidate, request.scales.metric.components,
                    request.scales.metric.eigenvalue_scale, request.scales.mass_scale,
                    limits.cancellation, plan));
                if (bounds.residual > request.accuracy.residual.budget ||
                    bounds.normalization > request.accuracy.normalization.budget ||
                    bounds.orthogonality > request.accuracy.orthogonality.budget ||
                    bounds.orthogonality >= 1.)
                    partition_fail(FailureCode::PrecisionUnresolved);
                check_budget();
                const auto finish = [&] {
                    return BeamRestSpectrum<decltype(original)>{std::move(original),
                                                                std::move(free),
                                                                std::move(candidate.eigenvalues),
                                                                std::move(candidate.basis),
                                                                bounds.residual,
                                                                bounds.normalization,
                                                                bounds.orthogonality,
                                                                {}};
                };
                if constexpr (std::same_as<Spectrum, PgBeamRestSpectrum>) {
                    Planes c{order, plan};
                    auto cr = partition_take(plan.allocate<double>(order, operation));
                    pack(original.damping.values(), c, nullptr, cr.values(), {}, false,
                         shell->binding.entries());
                    auto physical_c = std::move(c).finish(context.cache.matrix);
                    auto reactions = recover_clamp(original, candidate, order, work, plan);
                    check_budget();
                    return Spectrum{finish(),
                                    context,
                                    shell->endpoint,
                                    std::move(physical_k),
                                    std::move(physical_m),
                                    std::move(physical_c),
                                    std::move(kr),
                                    std::move(mr),
                                    std::move(cr),
                                    std::move(reactions),
                                    shell->binding.identity()};
                } else if constexpr (std::same_as<Spectrum, CaseBeamPreloadSpectrum>) {
                    auto reactions = recover_clamp(original, candidate, order, work, plan);
                    check_budget();
                    return Spectrum{finish(), std::move(reactions)};
                } else {
                    return finish();
                }
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace

core::Result<CaseBeamRestSpectrum> solve_case_beam_rest_modes(
    const io::SiCase& source, const CaseBeamLoadedInitial& initial,
    const CaseBeamReference& reference, const CaseBeamConstitutiveReference& law,
    CaseBeamMassGenerations generations, const eig::GeneralizedRequest& request,
    const sd::BeamLogPrecision& log, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& limits, std::uint64_t interval_steps,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    const auto build = [&] {
        return CaseBeamInertiaNewton::linearize_rest(source, initial, reference, law, generations,
                                                     log, geometry, limits, workspace, plan);
    };
    return solve_rest<CaseBeamRestSpectrum>(source, initial.state().placement(), &initial, {}, {},
                                            build, generations, request, geometry, limits,
                                            interval_steps, plan);
}

core::Result<CaseBeamWeldSpectrum>
solve_case_weld_rest_modes(const io::SiCase& source, std::span<const CaseBeamWeldMember> chain,
                           std::span<const core::EvaluationTarget> targets,
                           CaseBeamMassGenerations generations,
                           const eig::GeneralizedRequest& request, const sd::BeamLogPrecision& log,
                           const structure::PgReferenceLimits& geometry,
                           const CaseBeamMassLimits& limits, std::uint64_t interval_steps,
                           CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    if (chain.empty())
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    const auto build = [&] {
        return CaseBeamWeldRest::assemble(source, chain, generations, log, geometry, limits,
                                          workspace, plan);
    };
    return solve_rest<CaseBeamWeldSpectrum>(source, chain.front().trial.placement(), nullptr, chain,
                                            targets, build, generations, request, geometry, limits,
                                            interval_steps, plan);
}

core::Result<PgBeamRestSpectrum>
solve_pg_beam_rest_modes(const io::SiCase& source, std::span<const CaseBeamWeldMember> chain,
                         std::span<const core::EvaluationTarget> targets,
                         CaseBeamMassGenerations generations, const PgBeamRestAttachment& shell,
                         const eig::GeneralizedRequest& request, const sd::BeamLogPrecision& log,
                         const structure::PgReferenceLimits& geometry,
                         const CaseBeamMassLimits& limits, std::uint64_t interval_steps,
                         CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    if (chain.empty())
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    const auto build = [&] {
        return CaseBeamWeldRest::assemble(source, chain, generations, log, geometry, limits,
                                          workspace, plan);
    };
    return solve_rest<PgBeamRestSpectrum>(source, chain.front().trial.placement(), nullptr, chain,
                                          targets, build, generations, request, geometry, limits,
                                          interval_steps, plan, nullptr, &shell);
}

core::Result<CaseBeamPreloadSpectrum> solve_case_weld_preload_modes(
    const io::SiCase& source, const CaseBeamWeldPreload& owner,
    std::span<const core::EvaluationTarget> targets, CaseBeamMassGenerations generations,
    const eig::GeneralizedRequest& request, const structure::PgReferenceLimits& geometry,
    const CaseBeamMassLimits& limits, std::uint64_t interval_steps,
    core::ResourcePlan& plan) noexcept {
    const auto& preload = owner.view();
    const auto trials = preload.state.trials.values();
    if (trials.empty() || !trials.front())
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    // Symmetry comes from the elastic energy and linear load potential.
    // Overlap of interval entries alone cannot certify a conservative load.
    if (!preload.conservative || !preload.time_zero)
        return std::unexpected(core::Failure{FailureCode::Unsupported, operation});
    const auto build = [&]() -> core::Result<CaseBeamPreloadSnapshot> {
        return sd::partition_entry([&]() -> core::Result<CaseBeamPreloadSnapshot> {
            const auto snapshot = [&]<class T>(std::span<const T> values) {
                auto copy =
                    partition_take(plan.allocate<T>(sd::partition_index(values.size()), operation));
                std::ranges::copy(values, copy.values().begin());
                return copy;
            };
            auto identities = partition_take(plan.allocate<std::optional<core::EvaluationTarget>>(
                sd::partition_index(targets.size()), operation));
            std::ranges::copy(targets, identities.values().begin());
            return CaseBeamPreloadSnapshot{snapshot(preload.stiffness.values()),
                                           snapshot(preload.mass.values()), std::move(identities)};
        });
    };
    return solve_rest<CaseBeamPreloadSpectrum>(source, trials.front()->placement(), nullptr, {},
                                               targets, build, generations, request, geometry,
                                               limits, interval_steps, plan, &preload);
}
} // namespace uvlas::coupling::detail
