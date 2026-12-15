#include "pg_beam_rest_shell.hpp"

#include "case_pg_interval_private.hpp"
#include "structure/pg_flat_sparse_tangent.hpp"
#include "structure/pg_reference_arithmetic.hpp"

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

void tangent_block(const Shell& x, core::NumericalGeneration generation,
                   const sd::PgFlatRestViscosity* viscosity, std::span<BeamMassInterval> out) {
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
}

core::PlannedBuffer<V> mass_action(const Shell& x, std::span<const V> seed,
                                   sd::ReferenceArithmetic& math) {
    auto sum = buffer<V>(x.count, x.plan);
    const auto field = partition_take(
        sd::PgFlatPlacement::prepare_direction(x.patch, {x.basis, seed}, x.limits, x.plan));
    const auto volumes = partition_take(x.partition.volumes());
    const auto layers = partition_take(x.partition.layers());
    for (std::size_t i = 0; i < volumes.size(); ++i) {
        const auto layer = layers[static_cast<std::size_t>(volumes[i].layer)].id;
        const auto result =
            partition_take(field.mass_volume(x.patch, partition_index(i), layer,
                                             x.law.density_kg_m3(), x.moments, x.limits, x.plan));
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

void mass(const Shell& x, sd::BeamReferenceFrame frame, std::span<BeamMassInterval> out) {
    sd::ReferenceArithmetic math{x.limits, x.plan};
    math.admit(partition_add(sd::reference_live_rationals, partition_mul(36, x.count)));
    const auto multipliers = buffer<V>(x.support.rows().size(), x.plan);
    std::array<core::PlannedBuffer<V>, 6> rigid;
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
        const auto action = mass_action(x, native.values(), math);
        for (std::size_t j = 0; j < size; ++j) {
            const auto col = first + j;
            native.values()[col][j] = {};
            for (std::size_t i = col; i < x.count; ++i)
                matrix.values()[triangle(i) + col] = x.enclose(action.values()[i][j]);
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
            result.order_ = order;
            const auto moments = partition_take(sd::PgFlatMoments::prepare(limits, plan));
            const auto source =
                partition_take(partition_take(patch.conditioning().reference_basis())->source());
            p::Work work{0, interval_steps, limits.cancellation};
            const Shell x{patch,         support,          law,       limits, moments, basis,
                          result.chart_, source.partition, workspace, plan,   work,    count,
                          free};
            for (std::size_t i = 0; i < 9; ++i)
                result.frame_.rotation[i] = math.copy(frame.rotation[i]);
            for (std::size_t i = 0; i < 3; ++i)
                result.frame_.origin_metres[i] = math.copy(frame.origin_metres[i]);
            result.mass_ = buffer<BeamMassInterval>(triangle(order + 6), plan);
            result.stiffness_ = buffer<BeamMassInterval>(triangle(order), plan);
            if (viscosity) {
                result.damping_ = buffer<BeamMassInterval>(triangle(order), plan);
                tangent_block(x, generation, viscosity, result.damping_.values());
            }
            tangent_block(x, generation, nullptr, result.stiffness_.values());
            mass(x, frame, result.mass_.values());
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
                                PgBeamRestViscousBlock{stiffness_.values(), damping_.values()}};
}
} // namespace uvlas::coupling::detail
