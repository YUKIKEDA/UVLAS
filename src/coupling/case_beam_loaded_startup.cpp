#include "case_beam_loaded_startup.hpp"

#include "case_pg_interval_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_polynomials.hpp"

#include <algorithm>
#include <chrono>

namespace uvlas::coupling::detail {
namespace {
namespace sd = structure::detail;
namespace p = aero::detail::p1;
namespace en = enclosed_linear;
namespace a = aero::detail;
using core::FailureCode;
using sd::partition_fail;
using sd::partition_take;
constexpr auto operation = core::Operation::Initialize;
constexpr io::SchemaDimension seconds{{0, 0, 1, 0}}, unitless{{0, 0, 0, 0}};

template <class Field>
structure::ExactRational exact_si(const io::SiCase& source, Field field,
                                  io::SchemaDimension expected, sd::ReferenceArithmetic& math) {
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.pi_power != 0 || recipe.dimensions.exponents != expected.exponents)
        partition_fail(FailureCode::Unsupported);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

core::EvaluationReport measured_initial_report(const CaseBeamStepTrial& step,
                                               const CaseBeamInitialAccelerationBalance& recovered,
                                               const CaseBeamEndpointBalanceRequest& request,
                                               p::Work& work) {
    const auto& trial = step.trial();
    const auto& model = trial.model();
    const auto target = trial.target();
    const auto residual = recovered.physical.original_residual.values();
    if (recovered.supports.target != target ||
        residual.size() != 12 + recovered.supports.rows.size() ||
        request.scales.residual.size() != residual.size())
        partition_fail(FailureCode::StaleGeneration);
    double maximum{};
    const auto tolerance = en::finite_word(request.original.original_absolute);
    for (std::size_t i = 0; i < residual.size(); ++i) {
        const auto& row = residual[i];
        if (!row)
            partition_fail(FailureCode::PrecisionUnresolved);
        const auto scale = en::finite_word(request.scales.residual[i]);
        const auto norm = p::divide(p::absolute(en::physical_enclosure(*row, work)),
                                    p::multiply(scale, tolerance, work), work);
        maximum = std::max(maximum, en::outward_word(norm.upper));
    }
    const auto assess = [&](std::size_t index, double bound) {
        const auto requirement = model.requirements()[index];
        if (requirement.budget != 1.)
            partition_fail(FailureCode::InvalidInput);
        return partition_take(core::ErrorCertificate::assess(
            {requirement.observation, requirement.scope, target.numerical_generation,
             requirement.representation},
            requirement.budget, bound));
    };
    // The initial right limit uses the validated exact Case frames and twist.
    // The retained initial state has no step truncation or pose projection.
    // Physical acceleration is a separate recovered value, constrained by the
    // original interval balance above and kept with this accepted state.
    return partition_take(core::EvaluationReport::create(
        model, target, {assess(0, maximum), assess(1, 0.), assess(2, 0.), assess(3, 0.)}));
}
} // namespace

core::Result<CaseBeamLoadedInitial> CaseBeamLoadedInitial::initialize(
    const io::SiCase& source, const CaseBeamReference& reference,
    const CaseBeamConstitutiveReference& law, const case_clock_detail::Grid& clock,
    CaseBeamMassGenerations generations, const core::Model& model, CaseBeamStartupIdentity identity,
    const CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& mass,
    const CaseBeamEndpointBalanceRequest& balance, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan, const CaseBeamInitialStateAccuracy* state_accuracy) noexcept {
    const auto started = std::chrono::steady_clock::now();
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CaseBeamLoadedInitial> {
            try {
                sd::ReferenceArithmetic exact{geometry, plan};
                exact.admit();
                exact.cancel();
                const auto root = partition_take(partition_take(source.source_case()).get().root());
                const auto resources = root.resources.record();
                if (root.model.record().supports.size() != 0 && state_accuracy == nullptr)
                    partition_fail(FailureCode::Unsupported);
                if (clock.intervals.size() == 0 ||
                    clock.intervals.values().front().restart != CaseClockRestart::ItemInitial)
                    partition_fail(FailureCode::Unsupported);
                if (resources.maximum_steps.unsigned_value() == 0 ||
                    plan.byte_limit() > resources.maximum_memory_bytes.unsigned_value())
                    partition_fail(FailureCode::ResourceExceeded);
                if (geometry.cancellation != mass.cancellation)
                    partition_fail(FailureCode::StaleGeneration);

                p::Work work{0, balance.maximum_interval_steps, mass.cancellation};
                const auto newton = root.numerics.record().newton.record();
                const auto tolerance = exact_si(source, newton.absolute, unitless, exact);
                const auto upper = case_pg_intervals::rational(
                                       tolerance, geometry.algebra.maximum_value_bits, work)
                                       .lower;
                if (p::compare(en::finite_word(balance.original.original_absolute).upper, upper) >
                    0)
                    partition_fail(FailureCode::InvalidInput);
                if (state_accuracy != nullptr &&
                    (p::compare(state_accuracy->position_fraction.upper, upper) > 0 ||
                     p::compare(state_accuracy->velocity_fraction.upper, upper) > 0))
                    partition_fail(FailureCode::InvalidInput);
                const auto wall_seconds =
                    exact_si(source, resources.maximum_wall_seconds, seconds, exact);
                const auto wall = case_pg_intervals::rational(
                                      exact.mul(wall_seconds, exact.constant("1000000000")),
                                      geometry.algebra.maximum_value_bits, work)
                                      .lower;
                const auto check_budget = [&] {
                    exact.cancel();
                    const auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(
                                             std::chrono::steady_clock::now() - started)
                                             .count();
                    if (p::compare(p::integer(elapsed).upper, wall) >= 0)
                        partition_fail(FailureCode::ResourceExceeded);
                };
                check_budget();
                auto nodes = partition_take(
                    prepare_case_beam_cold_start_nodes(source, reference, geometry, plan));
                auto step = partition_take(CaseBeamStepTrial::initial(
                    model, identity.trial, identity.numerical, reference, generations,
                    {clock.stamp, 0, 0, aero::detail::pchip::RequestedSide::Right},
                    std::move(nodes), model.requirements()[0].representation, geometry, plan));
                auto physical = partition_take(CaseBeamInertiaNewton::recover_initial(
                    source, reference, law, step.placement(), generations, clock, step.trial(),
                    step.velocity(), clock_limits, log, geometry, mass, balance, workspace, plan,
                    state_accuracy));
                const auto report = measured_initial_report(step, physical, balance, work);
                check_budget();
                auto accepted = partition_take(
                    step.commit_initial(report, identity.accepted, mass.cancellation));
                return CaseBeamLoadedInitial{std::move(accepted), std::move(physical)};
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const sd::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
