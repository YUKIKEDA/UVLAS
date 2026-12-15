#include "pg_beam_rest_shell.hpp"

#include "case_pg_interval_private.hpp"
#include "structure/pg_flat_sparse_tangent.hpp"
#include "structure/pg_reference_hash.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace sd = structure::detail;
namespace p = aero::detail::p1;
using core::FailureCode;
using sd::partition_add;
using sd::partition_fail;
using sd::partition_index;
using sd::partition_mul;
using sd::partition_take;
using R = pg::ExactRational;
using V = pg::PgCartesianExactPosition;
constexpr auto operation = core::Operation::LinearizeEquilibrium;
std::size_t triangle(std::size_t n) {
    return partition_mul(n, partition_add(n, 1)) / 2;
}
template <class T>
auto buffer(std::size_t n, core::ResourcePlan& plan) {
    return partition_take(plan.allocate<T>(partition_index(n), operation));
}

PgBeamShellIdentity shell_identity(sd::ReferenceArithmetic& math, pg::PgSparseChartIdentity chart,
                                   sd::BeamReferenceFrame frame, const pg::PgShellElasticLaw& law,
                                   const sd::PgFlatRestViscosity* viscosity) {
    sd::ReferenceHash digest{math};
    constexpr std::string_view tag = "uvlas.pg.beam.rest-shell.v1";
    digest.bytes(tag.data(), tag.size());
    digest.bytes(chart.bytes.data(), chart.bytes.size());
    for (const auto& x : frame.rotation)
        digest.rational(x);
    for (const auto& x : frame.origin_metres)
        digest.rational(x);
    digest.rational(law.density_kg_m3());
    for (const auto& x : law.stiffness()) {
        digest.rational(x.rational);
        digest.rational(x.radical);
    }
    digest.word(viscosity ? 1 : 0);
    if (viscosity) {
        digest.rational(viscosity->lambda);
        digest.rational(viscosity->twice_mu);
    }
    return {digest.result().bytes};
}

struct Shell {
    const pg::PgPreparedPatch& patch;
    const pg::PgRigidSupportRows& support;
    const pg::PgShellElasticLaw& law;
    const pg::PgReferenceLimits& limits;
    const sd::PgFlatMoments& moments;
    pg::PgPreparedPatchIdentity basis;
    pg::PgSparseChartIdentity chart;
    const pg::PgIntegrationPartition& partition;
    core::Workspace& workspace;
    core::ResourcePlan& plan;
    p::Work& work;
    std::size_t count{}, free{};
    [[nodiscard]] p::Interval enclose(const R& value) const {
        return case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    }
};

sd::PgFlatSparseTangent tangent_block(const Shell& x, core::NumericalGeneration generation,
                                      const sd::PgFlatRestViscosity* viscosity,
                                      std::span<BeamMassInterval> out) {
    const auto& limits = x.limits;
    auto& plan = x.plan;
    const auto native = triangle(partition_mul(x.count, 3));
    auto tangent = partition_take(
        sd::PgFlatSparseTangent::prepare(x.chart, partition_index(x.count), native, plan));
    const auto placement = partition_take(sd::PgFlatPlacement::prepare(
        x.patch, {x.basis, x.patch.reference_coordinates()}, limits, plan));
    auto basis_ws = partition_take(sd::PgFlatOriginalBasisWorkspace::prepare(limits, plan));
    auto tangent_ws =
        partition_take(sd::PgFlatNativeTangentWorkspace::prepare(native, limits, plan));
    auto columns = buffer<core::Index>(x.count, plan);
    for (std::size_t i = 0; i < x.count; ++i)
        columns.values()[i] = partition_index(i);
    const auto volumes = partition_take(x.partition.volumes());
    for (std::size_t i = 0; i < volumes.size(); ++i) {
        const auto state =
            partition_take(placement.gradient(x.patch, partition_index(i), limits, plan));
        if (!viscosity) {
            const auto original = partition_take(sd::integrate_pg_flat_original_elastic_action(
                x.patch, x.moments, x.law, state, nullptr, limits, plan));
            for (const auto& row : original.original_force.values())
                for (const auto& entry : row)
                    if (entry.lower.sign() != 0 || entry.upper.sign() != 0)
                        partition_fail(FailureCode::Unsupported);
        }
        const auto basis = partition_take(sd::PgFlatOriginalBasisVolume::prepare(
            x.patch, state, columns.values(), limits, plan, &basis_ws));
        const auto moments = partition_take(
            viscosity ? sd::PgFlatTangentMoments::prepare_viscosity(x.moments, *viscosity, state,
                                                                    limits, plan)
                      : sd::PgFlatTangentMoments::prepare(x.moments, x.law, state, limits, plan));
        auto k = partition_take(moments.assemble_native(
            basis, native, limits, plan, sd::PgFlatTangentAssembly::Exact, &tangent_ws));
        partition_take(tangent.append_owned(0, partition_index(x.count), k, limits, plan));
        partition_take(tangent_ws.recycle(std::move(k)));
    }
    const auto order = partition_mul(3, x.free);
    const auto residual = buffer<pg::PgShellCartesianEnclosure>(x.count, plan);
    const auto system = partition_take(sd::PgFlatReducedSystem::prepare(
        x.support.chart(), {x.chart, residual.values()}, tangent, generation,
        {limits, limits, limits, order, partition_mul(order, order),
         sd::PgFlatTangentRetention::OriginalEnclosure},
        x.workspace, plan));
    const auto exact = system.original_tangent();
    if (!exact || exact->entry_radius.sign() != 0)
        partition_fail(FailureCode::PrecisionUnresolved);
    const auto indices = system.center().row_indices(), offsets = system.center().column_offsets();
    // The retained lower triangle can share the full CSC pattern or omit
    // strictly upper slots. Never use a full offset for a packed coefficient.
    const auto lower = exact->lower_centers;
    const bool packed = lower.size() != indices.size();
    std::size_t next = 0;
    for (std::size_t j = 0; j < order; ++j) {
        for (auto pos = offsets[j]; pos < offsets[j + 1]; ++pos) {
            const auto slot = static_cast<std::size_t>(pos);
            const auto i = static_cast<std::size_t>(indices[slot]);
            if (i < j)
                continue;
            const auto index = packed ? next++ : slot;
            if (index >= lower.size())
                partition_fail(FailureCode::InvalidInput);
            out[triangle(i) + j] = x.enclose(lower[index]);
        }
    }
    if (packed && next != lower.size())
        partition_fail(FailureCode::InvalidInput);
    return tangent;
}

core::PlannedBuffer<V> mass_action(const Shell& x, std::span<const V> seed,
                                   sd::ReferenceArithmetic& math) {
    auto sum = buffer<V>(x.count, x.plan);
    const auto field = partition_take(
        sd::PgFlatPlacement::prepare_direction(x.patch, {x.basis, seed}, x.limits, x.plan));
    sd::PgFlatMassScratch scratch{x.plan};
    const auto volumes = partition_take(x.partition.volumes());
    const auto layers = partition_take(x.partition.layers());
    for (std::size_t i = 0; i < volumes.size(); ++i) {
        const auto layer = layers[static_cast<std::size_t>(volumes[i].layer)].id;
        const auto result =
            partition_take(field.mass_volume(x.patch, partition_index(i), layer,
                                             x.law.density_kg_m3(), x.moments, x.limits, scratch));
        if (result.action_kg_metres.size() != x.count)
            partition_fail(FailureCode::StaleGeneration);
        for (std::size_t j = 0; j < x.count; ++j)
            for (std::size_t k = 0; k < 3; ++k) {
                auto& y = sum.values()[j][k];
                y = math.add(y, result.action_kg_metres.values()[j][k]);
            }
    }
    return sum;
}

void mass(const Shell& x, sd::BeamReferenceFrame frame, std::span<BeamMassInterval> out,
          std::array<core::PlannedBuffer<V>, 6>& rigid, std::span<R> exact) {
    sd::ReferenceArithmetic math{x.limits, x.plan};
    math.admit(partition_add(sd::reference_live_rationals,
                             partition_add(partition_mul(36, x.count), exact.size())));
    const auto multipliers = buffer<V>(x.support.rows().size(), x.plan);
    const auto coords = x.patch.reference_coordinates();
    const auto b = x.patch.translation();
    // World translations and infinitesimal rotations about the right axes.
    for (std::size_t j = 0; j < 6; ++j) {
        rigid[j] = buffer<V>(x.count, x.plan);
        V translation{}, rotation{};
        (j < 3 ? translation : rotation)[j % 3] = math.constant("1");
        for (std::size_t i = 0; i < x.count; ++i) {
            auto& v = rigid[j].values()[i];
            if (j < 3) {
                v[j] = math.copy(b[i]);
                continue;
            }
            V arm;
            for (std::size_t k = 0; k < 3; ++k)
                arm[k] = math.sub(coords[i][k], math.mul(b[i], frame.origin_metres[k]));
            for (std::size_t k = 0; k < 3; ++k) {
                const auto a = (k + 1) % 3, c = (k + 2) % 3;
                v[k] = math.sub(math.mul(frame.rotation[3 * a + j - 3], arm[c]),
                                math.mul(frame.rotation[3 * c + j - 3], arm[a]));
            }
        }
        const auto checked = partition_take(
            sd::evaluate_pg_beam_trace(x.support,
                                       {x.chart, coords, rigid[j].values(), multipliers.values(),
                                        frame, frame, frame, frame, translation, rotation},
                                       x.limits, x.plan));
        for (const auto rows : {checked.gap.values(), checked.differential.values()})
            for (const auto& row : rows)
                for (const auto& v : row)
                    if (v.sign() != 0)
                        partition_fail(FailureCode::InvalidInput);
    }
    const auto transpose = [&](std::span<const V> values) {
        auto dual = partition_take(
            x.support.chart().transpose({x.chart, values}, x.limits, x.workspace, x.plan));
        if (dual.independent_force.size() != x.free)
            partition_fail(FailureCode::StaleGeneration);
        return std::move(dual.independent_force);
    };
    for (std::size_t j = 0; j < 6; ++j) {
        const auto action = mass_action(x, rigid[j].values(), math);
        for (std::size_t i = j; i < 6; ++i) {
            R product;
            for (std::size_t k = 0; k < x.count; ++k)
                for (std::size_t axis = 0; axis < 3; ++axis)
                    product = math.add(
                        product, math.mul(rigid[i].values()[k][axis], action.values()[k][axis]));
            out[triangle(i) + j] = x.enclose(product);
        }
        const auto interior = transpose(action.values());
        for (std::size_t i = 0; i < x.free; ++i)
            for (std::size_t k = 0; k < 3; ++k)
                out[triangle(6 + 3 * i + k) + j] = x.enclose(interior.values()[i][k]);
    }
    // Material and chart act identically on all three Cartesian axes.
    // Apply unit probes to M first. Integrating the high-denominator
    // chart coefficients in each volume would repeat the same contraction.
    auto native = buffer<V>(x.count, x.plan);
    auto matrix = buffer<BeamMassInterval>(triangle(x.count), x.plan);
    for (std::size_t first = 0; first < x.count;) {
        const auto size = std::min<std::size_t>(3, x.count - first);
        for (std::size_t j = 0; j < size; ++j)
            native.values()[first + j][j] = math.constant("1");
        auto action = mass_action(x, native.values(), math);
        for (std::size_t j = 0; j < size; ++j) {
            const auto col = first + j;
            native.values()[col][j] = {};
            for (std::size_t i = col; i < x.count; ++i) {
                matrix.values()[triangle(i) + col] = x.enclose(action.values()[i][j]);
                exact[triangle(i) + col] = std::move(action.values()[i][j]);
            }
        }
        first += size;
    }
    auto direction = buffer<V>(x.free, x.plan);
    auto chart = buffer<BeamMassInterval>(partition_mul(x.count, x.free), x.plan);
    for (std::size_t first = 0; first < x.free;) {
        const auto size = std::min<std::size_t>(3, x.free - first);
        for (std::size_t j = 0; j < size; ++j)
            direction.values()[first + j][j] = math.constant("1");
        const auto seed = partition_take(x.support.chart().tangent({x.chart, direction.values()},
                                                                   x.limits, x.workspace, x.plan));
        if (seed.size() != x.count)
            partition_fail(FailureCode::StaleGeneration);
        for (std::size_t j = 0; j < size; ++j) {
            const auto col = first + j;
            direction.values()[col][j] = {};
            for (std::size_t i = 0; i < x.count; ++i)
                chart.values()[x.count * col + i] = x.enclose(seed.values()[i][j]);
        }
        first += size;
    }
    auto product = buffer<BeamMassInterval>(x.count, x.plan);
    for (std::size_t j = 0; j < x.free; ++j) {
        for (std::size_t i = 0; i < x.count; ++i) {
            p::Interval value{};
            for (std::size_t k = 0; k < x.count; ++k) {
                const auto& m = matrix.values()[triangle(std::max(i, k)) + std::min(i, k)];
                value =
                    p::add(value, p::multiply(m, chart.values()[x.count * j + k], x.work), x.work);
            }
            product.values()[i] = value;
        }
        for (std::size_t i = j; i < x.free; ++i) {
            p::Interval value{};
            for (std::size_t k = 0; k < x.count; ++k)
                value = p::add(
                    value,
                    p::multiply(chart.values()[x.count * i + k], product.values()[k], x.work),
                    x.work);
            for (std::size_t axis = 0; axis < 3; ++axis)
                out[triangle(6 + 3 * i + axis) + 6 + 3 * j + axis] = value;
        }
    }
}
} // namespace

core::Result<PgBeamRestShell>
PgBeamRestShell::prepare(const pg::PgPreparedPatch& patch, const pg::PgRigidSupportRows& support,
                         sd::BeamReferenceFrame frame, const pg::PgShellElasticLaw& law,
                         core::NumericalGeneration generation, const pg::PgReferenceLimits& limits,
                         std::uint64_t maximum_entries, std::uint64_t interval_steps,
                         core::Workspace& workspace, core::ResourcePlan& plan,
                         const sd::PgFlatRestViscosity* viscosity) noexcept {
    return sd::partition_entry([&]() -> core::Result<PgBeamRestShell> {
        try {
            sd::ReferenceArithmetic math{limits, plan};
            math.admit();
            const auto& chart = support.chart();
            const auto& original = chart.original();
            const auto basis = partition_take(patch.info()).identity;
            if (original.layout().size() != 1 || original.sources().size() != 1 ||
                support.group_count() != 1 || support.rows().empty() ||
                chart.free_columns().empty() || !partition_take(original.info()).common_cartesian)
                partition_fail(FailureCode::Unsupported);
            if (original.layout().front().basis != basis)
                partition_fail(FailureCode::StaleGeneration);
            for (const auto& row : support.rows())
                if (!row.group || *row.group != 0)
                    partition_fail(FailureCode::Unsupported);
            const auto count = patch.reference_coordinates().size(),
                       free = chart.free_columns().size();
            const auto order = partition_mul(3, free);
            if (triangle(partition_mul(count, 3)) > maximum_entries ||
                triangle(partition_add(order, 6)) > maximum_entries ||
                partition_mul(order, order) > maximum_entries)
                partition_fail(FailureCode::ResourceExceeded);
            PgBeamRestShell result{generation};
            result.chart_ = partition_take(chart.identity());
            result.identity_ = shell_identity(math, result.chart_, frame, law, viscosity);
            result.order_ = order;
            const auto moments = partition_take(sd::PgFlatMoments::prepare(limits, plan));
            const auto source =
                partition_take(partition_take(patch.conditioning().reference_basis())->source());
            p::Work work{0, interval_steps, limits.cancellation};
            auto kernel_limits = limits;
            const Shell x{patch,         support,          law,       kernel_limits, moments, basis,
                          result.chart_, source.partition, workspace, plan,          work,    count,
                          free};
            for (std::size_t i = 0; i < 9; ++i)
                result.frame_.rotation[i] = math.copy(frame.rotation[i]);
            for (std::size_t i = 0; i < 3; ++i)
                result.frame_.origin_metres[i] = math.copy(frame.origin_metres[i]);
            result.mass_ = buffer<BeamMassInterval>(triangle(order + 6), plan);
            result.stiffness_ = buffer<BeamMassInterval>(triangle(order), plan);
            if (viscosity) {
                result.damping_ = buffer<BeamMassInterval>(triangle(order), plan);
                result.native_c_.emplace(
                    tangent_block(x, generation, viscosity, result.damping_.values()));
                math.reserve_nested_rationals(kernel_limits.algebra,
                                              result.native_c_->retained_rational_slots());
            }
            result.native_k_.emplace(
                tangent_block(x, generation, nullptr, result.stiffness_.values()));
            math.reserve_nested_rationals(kernel_limits.algebra,
                                          result.native_k_->retained_rational_slots());
            result.native_mass_ = buffer<R>(triangle(count), plan);
            mass(x, frame, result.mass_.values(), result.rigid_, result.native_mass_.values());
            math.cancel();
            return result;
        } catch (const p::ArithmeticFailure& error) {
            return std::unexpected(core::Failure{error.code, operation});
        }
    });
}
core::Result<PgBeamRestAttachment>
PgBeamRestShell::bind(pg::PgSparseChartIdentity chart, numerics::linear::Context context,
                      core::EvaluationTarget tip) const& noexcept {
    if (chart != chart_ || context.cache.matrix != generation_ || mass_.size() == 0 ||
        stiffness_.size() == 0)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    return PgBeamRestAttachment{context,
                                tip,
                                {frame_.rotation, frame_.origin_metres},
                                order_,
                                stiffness_.values(),
                                mass_.values(),
                                PgBeamRestBinding{stiffness_.values(),
                                                  mass_.values(),
                                                  damping_.values(),
                                                  {frame_.rotation, frame_.origin_metres},
                                                  generation_,
                                                  identity_}};
}
core::Result<PgBeamRestRecovery>
PgBeamRestShell::recover(const pg::PgPreparedPatch& patch, const pg::PgRigidSupportRows& support,
                         const PgBeamRestState& state, const pg::PgReferenceLimits& limits,
                         core::Workspace& workspace, core::ResourcePlan& plan) const noexcept {
    return sd::partition_entry([&]() -> core::Result<PgBeamRestRecovery> {
        sd::ReferenceArithmetic math{limits, plan};
        math.cancel();
        const auto& chart = support.chart();
        const auto layout = chart.original().layout();
        const auto coords = patch.reference_coordinates();
        const auto count = coords.size();
        if (!native_k_ || !native_mass_.size() || chart_ != state.chart ||
            generation_ != state.generation || partition_take(chart.identity()) != chart_ ||
            layout.size() != 1 || layout.front().basis != partition_take(patch.info()).identity ||
            rigid_.front().size() != count)
            partition_fail(FailureCode::StaleGeneration);
        if (state.external_force.size() != count || state.displacement.free.size() != order_ / 3 ||
            state.velocity.free.size() != order_ / 3 ||
            state.acceleration.free.size() != order_ / 3)
            partition_fail(FailureCode::InvalidInput);
        const auto slots = partition_add(
            sd::reference_live_rationals,
            partition_add(partition_add(native_mass_.size(), partition_mul(48, count)),
                          partition_mul(3, support.rows().size())));
        auto nested = limits;
        const auto k_slots = native_k_->retained_rational_slots();
        const auto c_slots = native_c_ ? native_c_->retained_rational_slots() : 0;
        math.admit(partition_add(slots, partition_add(k_slots, c_slots)));
        math.reserve_nested_rationals(nested.algebra, slots);
        const auto apply = [&](const sd::PgFlatSparseTangent& op, const auto& field,
                               std::uint64_t other) {
            auto budget = nested;
            math.reserve_nested_rationals(budget.algebra, other);
            return partition_take(op.apply({chart_, field.values()}, budget, plan));
        };
        auto lookup = nested;
        math.reserve_nested_rationals(lookup.algebra, partition_add(k_slots, c_slots));
        const auto lift = [&](const PgBeamRestVariation& variation) {
            auto field =
                partition_take(chart.tangent({chart_, variation.free}, lookup, workspace, plan));
            if (field.size() != count)
                partition_fail(FailureCode::StaleGeneration);
            for (std::size_t i = 0; i < count; ++i)
                for (std::size_t j = 0; j < 6; ++j)
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        auto& v = field.values()[i][axis];
                        v = math.add(v,
                                     math.mul(variation.endpoint[j], rigid_[j].values()[i][axis]));
                    }
            return field;
        };
        PgBeamRestRecovery out;
        out.displacement = lift(state.displacement);
        out.velocity = lift(state.velocity);
        out.acceleration = lift(state.acceleration);
        out.residual = apply(*native_k_, out.displacement, c_slots);
        const auto viscous =
            native_c_ ? apply(*native_c_, out.velocity, k_slots) : core::PlannedBuffer<V>{};
        for (std::size_t i = 0; i < count; ++i) {
            math.visit(count);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                auto& r = out.residual.values()[i][axis];
                r = math.sub(r, state.external_force[i][axis]);
                if (native_c_)
                    r = math.add(r, viscous.values()[i][axis]);
                for (std::size_t j = 0; j < count; ++j) {
                    const auto& m =
                        native_mass_.values()[triangle(std::max(i, j)) + std::min(i, j)];
                    r = math.add(r, math.mul(m, out.acceleration.values()[j][axis]));
                }
                for (std::size_t j = 0; j < 6; ++j)
                    out.endpoint_residual[j] = math.add(out.endpoint_residual[j],
                                                        math.mul(rigid_[j].values()[i][axis], r));
            }
        }
        auto dual = partition_take(
            chart.transpose({chart_, out.residual.values()}, lookup, workspace, plan));
        out.free_residual = std::move(dual.independent_force);
        out.multipliers = std::move(dual.original_multipliers);
        const sd::BeamReferenceFrame frame{frame_.rotation, frame_.origin_metres};
        const auto& rate = state.velocity.endpoint;
        V velocity, spin;
        for (std::size_t i = 0; i < 3; ++i) {
            velocity[i] = math.copy(rate[i]);
            spin[i] = math.copy(rate[i + 3]);
        }
        auto trace = partition_take(sd::evaluate_pg_beam_trace(
            support,
            {chart_, coords, out.velocity.values(), out.multipliers.values(), frame, frame, frame,
             frame, velocity, spin},
            lookup, plan));
        for (const auto& delta : trace.differential.values())
            for (const auto& entry : delta)
                if (entry.sign() != 0)
                    partition_fail(FailureCode::InvalidInput);
        out.shell_force = std::move(trace.shell_force);
        out.world_force = std::move(trace.world_force);
        out.local_moment = std::move(trace.local_moment);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            out.endpoint_power = math.add(out.endpoint_power,
                                          math.add(math.mul(out.world_force[axis], velocity[axis]),
                                                   math.mul(out.local_moment[axis], spin[axis])));
            for (std::size_t i = 0; i < count; ++i)
                out.shell_power =
                    math.add(out.shell_power, math.mul(out.shell_force.values()[i][axis],
                                                       out.velocity.values()[i][axis]));
        }
        if (math.add(out.shell_power, out.endpoint_power).sign() != 0)
            partition_fail(FailureCode::InvalidInput);
        math.cancel();
        return out;
    });
}

core::Result<PgBeamRestRecovery>
PgBeamRestShell::recover_mode(const pg::PgPreparedPatch& patch,
                              const pg::PgRigidSupportRows& support,
                              const PgBeamRestSpectrum& modes, core::EvaluationTarget endpoint,
                              core::NumericalGeneration mode_generation, std::size_t column,
                              const pg::PgReferenceLimits& limits, core::Workspace& workspace,
                              core::ResourcePlan& plan) const noexcept {
    return sd::partition_entry([&]() -> core::Result<PgBeamRestRecovery> {
        sd::ReferenceArithmetic math{limits, plan};
        math.cancel();
        const auto nodes = modes.original.nodes.values();
        if (!native_mass_.size() || modes.shell_identity != identity_ ||
            partition_take(support.chart().identity()) != chart_ ||
            modes.context.cache.matrix != generation_ || modes.endpoint != endpoint ||
            nodes.empty() || nodes.back().target != endpoint || nodes.size() % 2 ||
            modes.stiffness.generation() != generation_ || modes.mass.generation() != generation_ ||
            modes.basis.generation() != mode_generation ||
            modes.eigenvalues.generation() != mode_generation)
            partition_fail(FailureCode::StaleGeneration);
        const auto beam = partition_mul(3, nodes.size());
        const auto n = partition_add(beam, order_);
        if (column >= n || modes.free_coordinates.size() != n)
            partition_fail(FailureCode::InvalidInput);
        for (std::size_t i = 0; i < n; ++i) {
            math.visit(1);
            if (modes.free_coordinates.values()[i] != partition_add(i, 6))
                partition_fail(FailureCode::InvalidInput);
        }
        const auto retained = [&](const auto& data,
                                  std::size_t cols) -> const numerics::TwoWord<double>& {
            const auto* pair = std::get_if<numerics::TwoWord<double>>(&data.storage());
            if (!pair)
                partition_fail(FailureCode::PrecisionUnsupported);
            const auto shape = data.shape();
            const auto size = partition_mul(n, cols);
            if (shape.rows != partition_index(n) || shape.columns != partition_index(cols) ||
                shape.leading_dimension != shape.rows || pair->hi.values().size() != size ||
                pair->lo.values().size() != size)
                partition_fail(FailureCode::InvalidInput);
            return *pair;
        };
        const auto& basis = retained(modes.basis, n);
        const auto& eigenvalues = retained(modes.eigenvalues, 1);
        auto nested = limits;
        const auto slots = partition_add(
            sd::reference_live_rationals,
            partition_add(partition_mul(order_, 3), partition_mul(rigid_.front().size(), 3)));
        math.admit(slots);
        math.reserve_nested_rationals(nested.algebra, slots);
        const auto read = [&](const auto& pair, std::size_t index) {
            const auto word = [&](double x) {
                math.charge();
                return partition_take(R::from_binary64(x, math.leaf_limits, plan));
            };
            return math.add(word(pair.hi.values()[index]), word(pair.lo.values()[index]));
        };
        const auto factor = math.neg(read(eigenvalues, column));
        const auto offset = partition_add(partition_mul(column, n), beam - 6);
        auto u = buffer<V>(order_ / 3, plan);
        const auto v = buffer<V>(order_ / 3, plan);
        auto a = buffer<V>(order_ / 3, plan);
        const auto load = buffer<V>(rigid_.front().size(), plan);
        PgBeamRestState state{chart_,           generation_,      {{}, u.values()},
                              {{}, v.values()}, {{}, a.values()}, load.values()};
        for (std::size_t i = 0; i < order_ + 6; ++i) {
            auto& displacement =
                i < 6 ? state.displacement.endpoint[i] : u.values()[(i - 6) / 3][i % 3];
            auto& acceleration =
                i < 6 ? state.acceleration.endpoint[i] : a.values()[(i - 6) / 3][i % 3];
            displacement = read(basis, offset + i);
            acceleration = math.mul(factor, displacement);
        }
        return recover(patch, support, state, nested, workspace, plan);
    });
}
} // namespace uvlas::coupling::detail
