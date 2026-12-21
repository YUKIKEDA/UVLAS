#include "case_pg_flat_replay.hpp"

#include "case_pg_flat_newton_policy.hpp"
#include "flat_external_mesh.hpp"
#include "io/si_case_detail.hpp"
#include "io/source_digest.hpp"
#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
core::Result<void> CasePgFlatReplayState::restore_rhs(numerics::PrecisionBuffer<double>&& rhs,
                                                      const std::stop_token& stop) & noexcept {
    if (restored_ || system_.center().rows() == 0)
        return std::unexpected(
            core::Failure{core::FailureCode::StaleGeneration, core::Operation::Recover});
    auto changed = std::move(system_).with_restored_rhs(std::move(rhs), stop);
    if (!changed)
        return std::unexpected(changed.error());
    system_ = std::move(*changed);
    restored_ = true;
    return {};
}

core::Result<void> CasePgFlatReplay::borrow_reference(const CasePgFlatReplay& parent) & noexcept {
    if (retained_ || seed_ || !parent.checked_ || parent.retained_ || !parent.seed_ ||
        !parent.chart_ || !parent.patch_)
        return std::unexpected(
            core::Failure{core::FailureCode::StaleGeneration, core::Operation::PrepareModel});
    retained_ = &parent;
    return {};
}

core::Result<void>
CasePgFlatReplay::prepare_reference(const io::SiCase& source, const CasePgRuleBinding& gram,
                                    const CasePgFlatReplayLimits& limits,
                                    core::Workspace& workspace, core::ResourcePlan& plan,
                                    const io::detail::ReferencedCase* references) & noexcept {
    using structure::detail::partition_take;
    constexpr auto operation = core::Operation::PrepareModel;
    if (seed_)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation, {}});
    const auto& work = limits.trial.arithmetic;
    const auto stop = work.cancellation;
    auto result = core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<void> {
            try {
                if (stop.stop_requested())
                    return std::unexpected(
                        core::Failure{core::FailureCode::Cancelled, operation, {}});
                if (!retained_) {
                    const auto root =
                        partition_take(partition_take(source.source_case()).get().root());
                    const auto geometry = root.model.record().geometry;
                    if (geometry.size() == 1 && std::holds_alternative<io::schema::GeometryPg>(
                                                    partition_take(geometry.at(0)).record())) {
                        chart_.emplace(partition_take(prepare_case_pg_chart(
                            source, {&gram, 1}, limits.chart, workspace, plan, stop)));
                    } else if (references && geometry.size() == 2) {
                        chart_.emplace(partition_take(prepare_external_flat_chart(
                            source, *references, gram, limits.chart, workspace, plan, stop)));
                    } else {
                        return std::unexpected(
                            core::Failure{core::FailureCode::Unsupported, operation});
                    }
                    const auto rules =
                        partition_take(CasePgFlatQuadrature::prepare(source, work, plan));
                    auto traction = limits.traction;
                    traction.reference.cancellation = stop;
                    patch_.emplace(partition_take(CasePgFlatPreparedPatch::prepare(
                        source, *chart_, numerics::PatchId{gram.shell}, 1, rules, work,
                        limits.accuracy, traction, plan)));
                }
                const auto& reference = reference_owner();
                const std::array inputs{reference.patch_->trial_input()};
                auto trial = limits.trial;
                trial.constraint_call.cancellation = stop;
                seed_.emplace(partition_take(CasePgFlatIterate::reference(
                    source, *reference.chart_, inputs, trial, workspace, plan)));
                return {};
            } catch (const structure::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
    if (!result) {
        seed_.reset();
        patch_.reset();
        chart_.reset();
        result.error().operation = operation;
    }
    return result;
}

core::Result<CasePgFlatReplayState>
CasePgFlatReplay::prepare(const io::SiCase& source, const CasePgRuleBinding& gram,
                          const CasePgFlatReplayLimits& limits,
                          core::NumericalGeneration generation, core::Workspace& workspace,
                          core::ResourcePlan& plan, const CasePgFlatReplayBoundary* boundary,
                          const io::detail::ReferencedCase* references) & noexcept {
    using structure::detail::partition_take;
    constexpr auto operation = core::Operation::Recover;
    if (seed_)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation, {}});
    if (boundary && !boundary->before_tangent)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation, {}});
    if (const auto ready = prepare_reference(source, gram, limits, workspace, plan, references);
        !ready)
        return std::unexpected(core::Failure{ready.error().code, operation, ready.error().details});
    const auto& reference = reference_owner();
    const auto& work = limits.trial.arithmetic;
    const auto stop = work.cancellation;
    auto result = core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatReplayState> {
            try {
                if (boundary) {
                    const auto admitted = boundary->before_tangent(boundary->state);
                    if (!admitted)
                        return std::unexpected(admitted.error());
                }
                auto tangent = partition_take(seed_->trial().assemble_native_tangent(
                    limits.maximum_stiffness_entries, work, plan,
                    structure::detail::PgFlatTangentAssembly::Exact));
                auto reduction = limits.reduction;
                reduction.assembly.cancellation = stop;
                reduction.chart_call.cancellation = stop;
                reduction.tangent_call.cancellation = stop;
                auto system = partition_take(structure::detail::PgFlatReducedSystem::prepare(
                    reference.chart_->chart(), seed_->trial().residual(), tangent, generation,
                    reduction, workspace, plan));
                auto width = partition_take(
                    limits.accuracy.maximum_force_width_newtons.clone(work.algebra, plan));
                return CasePgFlatReplayState{*reference.chart_,  *reference.patch_, *seed_,
                                             std::move(tangent), std::move(system), limits,
                                             std::move(width)};
            } catch (const structure::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
    if (!result) {
        seed_.reset();
        patch_.reset();
        chart_.reset();
        result.error().operation = operation;
    }
    return result;
}
namespace {
namespace ls = numerics::linear;

// The retained sparse solve has no optional consumer requests. Its two
// original-system checks live in solve_pg_flat_correction. Never certify a
// physical observation that this algebraic consumer does not implement.
class ReplayAlgebraicConsumer final : public ls::ConsumerEvaluator<double> {
public:
    [[nodiscard]] numerics::SupportedPrecision supported_precision() const noexcept override {
        return numerics::SupportedPrecision::Binary64Only;
    }
    [[nodiscard]] core::Result<core::ErrorCertificate>
    assess(const numerics::PrecisionBuffer<double>&, const numerics::PrecisionBuffer<double>&,
           const ls::Context&, const ls::ConsumerCheck&, core::CertificateContext) const override {
        return std::unexpected(
            core::Failure{core::FailureCode::Unsupported, core::Operation::SolveLinear});
    }
};

ls::Context replay_context(const io::SchemaIdentity& source,
                           const structure::detail::PgFlatReducedSystem& system) {
    // A local matrix cache, never a cross-checkpoint compatibility digest.
    // Tie the physical input and exact chart to this RHS generation. There
    // is one trial at t=0, one sparse LLT backend and no wake or time grid.
    boost::hash2::sha2_256 hash;
    const auto chart = system.chart();
    hash.update(source.source.digest.bytes.data(), source.source.digest.bytes.size());
    hash.update(chart.bytes.data(), chart.bytes.size());
    const auto generation = system.projected_rhs().generation();
    return {{core::ModelFingerprint{io::detail::finish_source_digest(hash).bytes},
             core::ModelGeneration{1}, core::GeometryGeneration{1}, core::ChartGeneration{1},
             core::SparsityGeneration{1}, generation, core::ScaleGeneration{1},
             core::PrecisionGeneration{1}, core::Precision::Binary64, core::WakePolicyGeneration{0},
             core::TimeIntervalGeneration{0}, core::BackendGeneration{1}},
            core::TrialId{1},
            core::ScopeId{1},
            core::ScopeId{2},
            0.0};
}
} // namespace

core::Result<CasePgFlatEquilibriumLinear>
flat_replay_linear(const io::SiCase& source, const CasePgFlatReplayState& state) noexcept {
    using structure::detail::partition_take;
    constexpr auto operation = core::Operation::SolveLinear;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatEquilibriumLinear> {
            try {
                const auto& system = state.system();
                const auto& typed = partition_take(source.source_case()).get();
                const auto input = partition_take(typed.identity());
                const auto prepared = state.chart.static_source();
                if (!prepared || !io::detail::same_identity(input, *prepared) ||
                    system.center().rows() == 0 ||
                    system.chart() != state.seed.placement().identity)
                    return std::unexpected(
                        core::Failure{core::FailureCode::StaleGeneration, operation});

                const auto generation = system.projected_rhs().generation();
                // Reserve the full Newton RHS range first so that no later
                // right-hand side reuses a correction's numerical generation.
                const auto iterations = partition_take(typed.root())
                                            .numerics.record()
                                            .newton.record()
                                            .maximum_iterations.unsigned_value();
                const auto first = structure::detail::partition_add(generation.value(), iterations);
                static const ReplayAlgebraicConsumer consumer;
                return CasePgFlatEquilibriumLinear{replay_context(input, system),
                                                   core::RhsGeneration{generation.value()},
                                                   generation,
                                                   core::NumericalGeneration{first},
                                                   core::ObservationId{1},
                                                   core::ObservationId{2},
                                                   consumer};
            } catch (const structure::detail::PartitionAbort& error) {
                auto failure = error.failure;
                failure.operation = operation;
                return std::unexpected(failure);
            }
        });
}

core::Result<structure::detail::PgFlatNewtonCorrection>
solve_flat_replay_correction(const io::SiCase& source, const CasePgFlatReplayState& state,
                             const structure::PgReferenceLimits& work,
                             core::ResourcePlan& plan) noexcept {
    using structure::detail::partition_take;
    constexpr auto operation = core::Operation::SolveLinear;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<structure::detail::PgFlatNewtonCorrection> {
            try {
                if (work.cancellation.stop_requested())
                    return std::unexpected(core::Failure{core::FailureCode::Cancelled, operation});
                const auto linear = partition_take(flat_replay_linear(source, state));
                const auto& system = state.system();
                const auto policy = partition_take(
                    prepare_case_pg_flat_newton_policy(source, state.chart, work, plan));
                const ls::SparseOperator matrix{system.center(), linear.seed};
                const ls::Rhs<double> rhs{system.projected_rhs(), linear.seed, linear.first_rhs};
                const auto scales = partition_take(policy.scales(system.chart(), linear.seed));
                const ls::Precision<double> precision{
                    ls::RetainedPrecision{linear.first_correction}, {}, linear.evaluator};
                return structure::detail::solve_pg_flat_correction(
                    {matrix, system.tangent_radii(), rhs, system.original_rhs(), scales}, precision,
                    policy.linear_accuracy(linear.residual, linear.backward_error),
                    policy.linear_limits(), work, plan);
            } catch (const structure::detail::PartitionAbort& error) {
                auto failure = error.failure;
                failure.operation = operation;
                return std::unexpected(failure);
            }
        });
}
} // namespace uvlas::coupling::detail
