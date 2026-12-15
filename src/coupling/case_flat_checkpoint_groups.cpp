#include "case_flat_checkpoint_groups.hpp"

#include "case_pg_flat_newton_policy.hpp"
#include "case_pg_flat_replay.hpp"
#include "checkpoint_flat_projected_rhs.hpp"
#include "checkpoint_prepared_hash.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <bit>

namespace uvlas::coupling::detail {
namespace {
namespace cp = io::detail;
namespace pg = structure;
namespace linear = numerics::linear;
using core::FailureCode;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_take;
using Hash = CheckpointPreparedHash;

core::Result<void> emit_digest(const cp::CheckpointFingerprintRecord& record,
                               cp::CheckpointFingerprintSink& sink) noexcept {
    return sink.write(static_cast<const io::SourceDigest*>(record.source)->bytes);
}

/// Finite arithmetic and admission capacities consumed by a product call.
/// Cancellation and measurement state are invocation metadata.
void hash_reference_limits(CheckpointPreparedHash& hash, const structure::PgReferenceLimits& call) {
    hash.word(call.maximum_scalar_operations);
    hash.word(call.maximum_partition_visits);
    const auto& exact = call.algebra;
    hash.word(exact.maximum_input_characters);
    hash.word(exact.maximum_terms);
    hash.word(exact.maximum_raw_terms);
    hash.word(exact.maximum_axis_degree);
    hash.word(exact.maximum_total_degree);
    hash.word(exact.maximum_value_bits);
    hash.word(exact.maximum_work_bits);
    hash.word(std::holds_alternative<structure::ExactRequireProvenBound>(exact.external_memory));
    std::visit([&](const auto& limit) { hash.word(limit.bytes); }, exact.external_memory);
}

void algorithm(Hash& hash, const CasePgFlatTrialLimits& limits,
               const CasePgFlatNewtonPolicy& policy, const CasePgFlatQuadrature& quadrature) {
    hash_reference_limits(hash, limits.arithmetic);
    hash_reference_limits(hash, limits.constraint_call);
    hash.word(limits.maximum_volumes);
    hash.word(limits.maximum_subdivisions);
    const auto primary = partition_take(quadrature.primary());
    const auto independent = partition_take(quadrature.independent());
    const auto& controls = policy.newton();
    hash.word(controls.maximum_iterations);
    hash.word(controls.maximum_line_searches);
    hash.rational(controls.absolute);
    hash.rational(controls.relative);
    hash.rational(controls.correction);
    hash.rational(controls.minimum_step);
    hash.rational(controls.force_balance_cap);
    hash.rational(controls.constraint_position_cap);
    const auto solve = policy.linear_limits();
    hash.word(static_cast<std::uint64_t>(solve.maximum_order));
    hash.word(static_cast<std::uint64_t>(solve.maximum_rhs_columns));
    hash.word(static_cast<std::uint64_t>(solve.maximum_update_rank));
    hash.word(solve.maximum_refinements);
    const auto admission = solve.backend_memory.selection();
    hash.word(std::holds_alternative<linear::RequireProvenBound>(admission));
    std::visit([&](const auto& limit) { hash.word(limit.bytes); }, admission);
    const auto tolerance = policy.linear_accuracy(core::ObservationId{0}, core::ObservationId{0});
    hash.word(tolerance.norm == linear::Norm::Infinity ? 1 : 2);
    hash.word(std::bit_cast<std::uint64_t>(tolerance.absolute_tolerance));
    hash.word(std::bit_cast<std::uint64_t>(tolerance.relative_tolerance));
    hash.word(std::bit_cast<std::uint64_t>(tolerance.componentwise_backward_tolerance));
    for (const auto* rule : {&primary, &independent}) {
        const auto volume = rule->volume();
        // The lateral rule uses the same transverse and depth axes.
        for (const auto nodes : {volume.radial, volume.transverse, volume.depth}) {
            hash.word(nodes.size());
            for (const auto& node : nodes) {
                hash.rational(node.coordinate);
                hash.rational(node.weight);
            }
        }
    }
}

void model_inputs(Hash& hash, const io::SiCase& source, const io::schema::Case& root,
                  const CasePgFlatTrialPatch& patch, const pg::PgPreparedPatchInfo& info,
                  pg::detail::ReferenceArithmetic& math) {
    namespace schema = io::schema;
    const auto model = root.model.record();
    const auto analysis = root.analysis.record();
    const auto* statics = std::get_if<schema::AnalysisStatic>(&analysis);
    if (!statics || statics->physics.text() != "structural" || model.shells.size() != 1 ||
        (model.geometry.size() != 1 && model.geometry.size() != 2) || model.beams.size() ||
        model.masses.size() || model.joints.size() || model.aero_surfaces.size())
        partition_fail(FailureCode::Unsupported);
    const auto branch = statics->branch.record();
    if (!std::holds_alternative<schema::BranchSeedReference>(branch.seed.record()) ||
        !std::holds_alternative<schema::ContinuationFixed>(branch.continuation.record()))
        partition_fail(FailureCode::Unsupported);
    const auto shell = partition_take(model.shells.at(0)).record();
    hash.word(shell.id.unsigned_value());
    hash.word(shell.geometry.unsigned_value());
    // The replay owner accepts a second geometry only after the imported mesh
    // and material data qualify against the exact prepared shell. The digest
    // binds that physical geometry independently of node numbering or paths.
    hash.bytes(info.geometry.bytes);
    // The two lists are consumed in this order by the lateral load evaluator.
    const auto append = [&](const auto& loads) {
        hash.word(loads.size());
        for (std::size_t i = 0; i < loads.size(); ++i) {
            math.visit(1);
            const auto item = partition_take(loads.at(partition_index(i))).record();
            const auto* traction = std::get_if<schema::LoadTraction>(&item);
            if (!traction)
                partition_fail(FailureCode::Unsupported);
            const auto region = traction->region.record();
            if (region.target.record().id.unsigned_value() != shell.id.unsigned_value() ||
                region.target.record().kind.text() != "shell")
                partition_fail(FailureCode::Unsupported);
            hash.word(traction->id.unsigned_value());
            hash.word(region.boundary.unsigned_value());
            const auto vector = traction->spatial.record();
            const auto series = traction->multiplier.record();
            const auto* field = std::get_if<schema::ReferenceFieldConstant>(&vector);
            const auto* coefficient = std::get_if<schema::TimeSeriesConstant>(&series);
            if (!field || !coefficient)
                partition_fail(FailureCode::Unsupported);
            const auto read = [&](auto number) {
                math.charge();
                const auto recipe = partition_take(source.quantity(number)).recipe;
                if (recipe.pi_power != 0)
                    partition_fail(FailureCode::Unsupported);
                return partition_take(
                    io::materialize_rational(recipe, math.leaf_limits, math.plan));
            };
            const auto scale = read(partition_take(coefficient->value.at(0)));
            for (core::Index k = 0; k < 3; ++k)
                hash.rational(math.mul(scale, read(partition_take(field->value.at(k)))));
        }
    };
    append(shell.loads);
    append(statics->loads);
    hash.word(patch.force.newtons.size());
    for (const auto& column : patch.force.newtons.values())
        for (const auto& x : column) {
            hash.rational(x.lower);
            hash.rational(x.upper);
        }
}

} // namespace

CaseFlatCheckpointGroups::Groups CaseFlatCheckpointGroups::groups() const& noexcept {
    Groups result{};
    const auto entries = inputs_.values();
    if (entries.size() != result.size()) {
        // Empty record lists are legal for generic codecs. A moved-from owner must
        // instead yield a record that framing rejects before emitting any digest.
        static constexpr cp::CheckpointFingerprintRecord unavailable{};
        result.fill({1, {&unavailable, 1}});
        return result;
    }
    for (std::size_t i = 0; i < entries.size(); ++i)
        result[i] = {1, {&entries[i].record, 1}};
    return result;
}

core::Result<io::SourceDigest>
CaseFlatCheckpointGroups::version_digest(core::ResourcePlan& plan, core::Operation operation,
                                         const std::stop_token& stop) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<io::SourceDigest> {
            try {
                // Only the two fixed codec names are present; no rational scratch is needed.
                Hash hash{"pg-flat-rhs-v2", plan, operation, stop, {1, 8}};
                for (const auto name : {checkpoint_flat_projected_rhs_high_name,
                                        checkpoint_flat_projected_rhs_low_name}) {
                    hash.word(name.size());
                    hash.bytes(std::as_bytes(std::span{name}));
                }
                return hash.finish();
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const aero::detail::p1::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}

core::Result<CaseFlatCheckpointGroups>
CaseFlatCheckpointGroups::prepare(const io::SiCase& source, const CasePgFlatReplayState& state,
                                  core::ResourcePlan& plan, core::Operation operation,
                                  const std::stop_token& stop) noexcept {
    const auto& chart = state.chart;
    const auto& owner = state.patch;
    const auto& seed = state.seed;
    const auto& system = state.system();
    const auto& trial_limits = state.trial_;
    auto result = core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CaseFlatCheckpointGroups> {
            try {
                if (stop.stop_requested())
                    partition_fail(FailureCode::Cancelled);
                if (state.restored_ || system.center().rows() == 0)
                    partition_fail(FailureCode::StaleGeneration);
                if (chart.patch_count() != 1 || chart.motion() != nullptr ||
                    seed.accepted_step().sign() != 0)
                    partition_fail(FailureCode::Unsupported);
                const auto& input = partition_take(source.source_case()).get();
                const auto identity = partition_take(input.identity());
                const auto patch = owner.trial_input();
                const auto& exact = chart.chart();
                const auto id = partition_take(exact.identity());
                const auto layout = exact.original().layout();
                const auto* actual = partition_take(chart.patch(0));
                const auto info = partition_take(actual->info());
                const auto& elasticity = patch.elasticity;
                if (layout.size() != 1 || layout.front().first != 0 ||
                    layout.front().id != patch.bound.shell() ||
                    layout.front().basis != info.identity || layout.front().count <= 0 ||
                    std::cmp_not_equal(layout.front().count, info.basis.rank) ||
                    std::cmp_not_equal(layout.front().count, patch.force.newtons.size()) ||
                    &patch.bound.patch() != actual || patch.force.patch != info.identity ||
                    patch.force.shell != patch.bound.shell() || !chart.static_source() ||
                    !cp::same_identity(identity, *chart.static_source()) ||
                    !cp::same_identity(identity, patch.bound.source()) ||
                    !cp::same_identity(identity, patch.force.source) ||
                    id != seed.placement().identity || seed.placement().values.empty() ||
                    system.chart() != id || system.center().rows() <= 0 ||
                    system.center().rows() != system.center().columns() ||
                    std::cmp_not_equal(system.center().rows(), system.original_rhs().size()) ||
                    std::cmp_not_equal(system.center().rows(), system.projected_rhs().shape().rows))
                    partition_fail(FailureCode::StaleGeneration);
                if (system.original_tangent() || !std::holds_alternative<numerics::TwoWord<double>>(
                                                     system.projected_rhs().storage()))
                    partition_fail(FailureCode::Unsupported);
                auto arithmetic = trial_limits.arithmetic;
                arithmetic.cancellation = stop;
                pg::detail::ReferenceArithmetic math{arithmetic, plan};
                math.admit();
                const auto bits = arithmetic.algebra.maximum_value_bits;
                const CheckpointPreparedHashLimits limits{
                    bits / 32 + static_cast<std::uint64_t>(bits % 32 != 0),
                    arithmetic.maximum_scalar_operations};
                const auto policy = partition_take(
                    prepare_case_pg_flat_newton_policy(source, chart, arithmetic, plan));
                const auto rules =
                    partition_take(CasePgFlatQuadrature::prepare(source, arithmetic, plan));
                auto data = partition_take(plan.allocate<Entry>(
                    partition_index(cp::checkpoint_fingerprint_members.size()), operation));
                const auto save = [&](std::size_t index, std::string_view key,
                                      io::SourceDigest digest) {
                    auto& entry = data.values()[index];
                    entry.digest = digest;
                    entry.record = {key, entry.digest.bytes.size(), &entry.digest, emit_digest};
                };
                const auto encode = [&](std::size_t index, std::string_view key,
                                        const auto& action) {
                    Hash hash{key, plan, operation, stop, limits};
                    action(hash);
                    save(index, key, hash.finish());
                };
                encode(0, "pg-reference-model-v1", [&](Hash& hash) {
                    model_inputs(hash, source, partition_take(input.root()), patch, info, math);
                });
                encode(1, "pg-fixed-basis-v1", [&](Hash& hash) {
                    hash.word(layout.front().id.value());
                    hash.word(static_cast<std::uint64_t>(layout.front().first));
                    hash.word(static_cast<std::uint64_t>(layout.front().count));
                    hash.bytes(info.identity.bytes);
                });
                save(2, "pg-static-material-v1",
                     partition_take(elasticity.materials_.checkpoint_flat_static_material_digest(
                         source, limits, arithmetic, plan, operation)));
                encode(3, "pg-static-constraints-v1", [&](Hash& hash) {
                    hash.bytes(id.bytes);
                    hash.word(exact.free_columns().size());
                    for (const auto col : exact.free_columns())
                        hash.word(static_cast<std::uint64_t>(col));
                });
                encode(4, "pg-static-sparse-llt-v2", [&](Hash& hash) {
                    hash_reference_limits(hash, state.traction_.reference);
                    hash.word(state.traction_.maximum_loads);
                    hash.word(state.traction_.maximum_atoms);
                    hash.word(state.traction_.maximum_layers);
                    hash.word(state.traction_.maximum_rule_nodes);
                    hash.word(state.traction_.maximum_points);
                    hash.word(state.fraction_bits_);
                    hash.word(state.sum_mode_ ==
                              CasePgLateralTractionSumMode::ExactFlatWhenRational);
                    hash.rational(state.width_);
                    hash_reference_limits(hash, state.reduction_.assembly);
                    hash_reference_limits(hash, state.reduction_.chart_call);
                    hash_reference_limits(hash, state.reduction_.tangent_call);
                    hash.word(state.reduction_.maximum_columns);
                    hash.word(state.reduction_.maximum_nonzeros);
                    hash.word(state.stiffness_entries_);
                    algorithm(hash, trial_limits, policy, rules);
                });
                encode(5, "pg-retained-precision-v1", [&](Hash& hash) {
                    hash.word(policy.shells_.size());
                    for (const auto& shell : policy.shells_.values()) {
                        for (const auto& scale : shell.position)
                            hash.rational(scale);
                        for (const auto& scale : shell.force)
                            hash.rational(scale);
                    }
                    hash.word(policy.constraints_.has_value());
                    if (policy.constraints_) {
                        for (const auto* axes :
                             {&policy.constraints_->position, &policy.constraints_->reaction_force,
                              &policy.constraints_->reaction_moment}) {
                            for (const auto& scale : *axes)
                                hash.rational(scale);
                        }
                        hash.rational(policy.constraints_->multiplier_work);
                    }
                    hash.word(policy.columns_.size());
                    for (const auto column : policy.columns_.values())
                        hash.word(static_cast<std::uint64_t>(column));
                    hash.word(policy.unknown_.size());
                    for (std::size_t i = 0; i < policy.unknown_.size(); ++i) {
                        hash.word(std::bit_cast<std::uint64_t>(policy.unknown_.values()[i]));
                        hash.word(std::bit_cast<std::uint64_t>(policy.residual_.values()[i]));
                    }
                });
                save(6, "pg-flat-rhs-v2", partition_take(version_digest(plan, operation, stop)));
                return CaseFlatCheckpointGroups{std::move(data)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const aero::detail::p1::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
    if (!result)
        result.error().operation = operation;
    return result;
}
} // namespace uvlas::coupling::detail
