#include "pg_flat_joint_response.hpp"

#include "pg_flat_correction.hpp"
#include "pg_flat_projection.hpp"
#include "pg_flat_sparse_tangent.hpp"

namespace uvlas::structure::detail {
namespace {
namespace ls = numerics::linear;
using core::FailureCode;
using R = ExactRational;
using V = PgCartesianExactPosition;
constexpr auto operation = core::Operation::LinearizeEquilibrium;

template <class T>
auto buffer(std::uint64_t size, core::ResourcePlan& plan) {
    return partition_take(plan.allocate<T>(partition_index(size), operation));
}

void check_limit(ReferenceArithmetic& math, const R& value, const R& limit) {
    if (math.compare(math.abs(value), limit) > 0)
        partition_fail(FailureCode::PrecisionUnresolved);
}
struct Problem {
    const PgSparseChart& chart;
    PgSparseChartInput load;
    const PgFlatJointRequest& request;
    ReferenceArithmetic& math;
    core::Workspace& workspace;
    std::size_t native{}, order{};
};

// A full face ties all six rigid motions. Point supports alone cannot
// establish that every connected component has lost its rigid modes.
void check_anchors(const PgGlobalConstraints& original, ReferenceArithmetic& math) {
    const auto layout = original.layout();
    struct Node {
        numerics::PatchId id{0};
        std::size_t parent{};
    };
    auto storage = buffer<Node>(layout.size(), math.plan);
    auto nodes = storage.values();
    math.visit(nodes.size());
    for (std::size_t i = 0; i < nodes.size(); ++i)
        nodes[i].id = layout[i].id;
    const auto key = [](const Node& node) { return node.id.value(); };
    std::ranges::sort(nodes, {}, key);
    for (std::size_t i = 0; i < nodes.size(); ++i)
        nodes[i].parent = i;
    const auto root = [&](numerics::PatchId id) {
        const auto it = std::ranges::lower_bound(nodes, id.value(), {}, key);
        if (it == nodes.end() || it->id != id)
            partition_fail(FailureCode::InvalidInput);
        auto i = static_cast<std::size_t>(it - nodes.begin());
        while (i != nodes.size() && nodes[i].parent != i) {
            math.visit(1);
            if (nodes[i].parent != nodes.size())
                nodes[i].parent = nodes[nodes[i].parent].parent;
            i = nodes[i].parent;
        }
        return i;
    };
    for (const auto& source : original.sources()) {
        math.visit(1);
        if (!source.overlaps)
            continue;
        const auto a = root(source.left), b = source.right ? root(*source.right) : nodes.size();
        if (a != b)
            nodes[std::min(a, b)].parent = std::max(a, b);
    }
    for (const auto& node : nodes)
        if (root(node.id) != nodes.size())
            partition_fail(FailureCode::RankUnresolved);
}

void validate(const Problem& p, std::span<const PgConstraintPatchBinding> patches) {
    auto& math = p.math;
    math.cancel();
    const auto& request = p.request;
    const auto& scales = request.scales;
    const auto& original = p.chart.original();
    const auto layout = original.layout();
    const auto count = partition_take(original.info()).columns;
    if (partition_take(p.chart.identity()) != p.load.identity)
        partition_fail(FailureCode::StaleGeneration);
    if (layout.size() != patches.size() || !std::cmp_equal(count, p.load.values.size()) ||
        scales.unknown_units.size() != p.order || scales.residual_units.size() != p.order ||
        scales.unknown.size() != p.order || scales.residual.size() != p.order ||
        request.maximum_gap_metres.sign() < 0 || request.maximum_imbalance_newtons.sign() < 0 ||
        request.maximum_constraint_work_joules.sign() < 0)
        partition_fail(FailureCode::InvalidInput);
    if (partition_index(p.order) > request.linear_limits.maximum_order)
        partition_fail(FailureCode::ResourceExceeded);
    constexpr ls::UnitDimensions m{1}, force{1, 1, -2};
    for (std::size_t i = 0; i < p.order; ++i) {
        math.visit(1);
        if (scales.unknown_units[i] != (i < p.native ? m : force) ||
            scales.residual_units[i] != (i < p.native ? force : m))
            partition_fail(FailureCode::InvalidInput);
    }
    check_anchors(original, math);
    auto q = buffer<V>(p.load.values.size(), math.plan);
    for (std::size_t i = 0; i < layout.size(); ++i) {
        const auto& patch = patches[i].patch;
        const auto& slot = layout[i];
        if (slot.id != patches[i].id || slot.basis != partition_take(patch.info()).identity)
            partition_fail(FailureCode::StaleGeneration);
        const auto ref = patch.reference_coordinates();
        for (std::size_t j = 0; j < ref.size(); ++j)
            for (std::size_t d = 0; d < 3; ++d)
                q.values()[static_cast<std::size_t>(slot.first) + j][d] = math.copy(ref[j][d]);
    }
    const auto residual = partition_take(
        original.residual({layout, q.values()}, math.limits, p.workspace, math.plan));
    for (const auto& row : residual.values())
        for (const auto& x : row)
            if (x.sign())
                partition_fail(FailureCode::Unsupported);
}

PgFlatSparseTangent assemble(const Problem& p, std::span<const PgConstraintPatchBinding> patches,
                             const PgShellElasticLaw& law) {
    auto& plan = p.math.plan;
    const auto& limits = p.math.limits;
    const auto layout = p.chart.original().layout();
    std::uint64_t total = 0, largest = 0;
    for (const auto& piece : layout) {
        const auto n = partition_mul(3, static_cast<std::uint64_t>(piece.count));
        const auto triangle = partition_mul(n, partition_add(n, 1)) / 2;
        total = partition_add(total, triangle);
        largest = std::max(largest, triangle);
    }
    if (total > p.request.maximum_native_entries)
        partition_fail(FailureCode::ResourceExceeded);
    auto tangent = partition_take(PgFlatSparseTangent::prepare(
        p.load.identity, partition_index(p.load.values.size()), total, plan));
    const auto moments = partition_take(PgFlatMoments::prepare(limits, plan));
    auto tw = partition_take(PgFlatNativeTangentWorkspace::prepare(largest, limits, plan));
    auto bw = partition_take(PgFlatOriginalBasisWorkspace::prepare(limits, plan));
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const auto& patch = patches[i].patch;
        const auto& slot = layout[i];
        const auto placement = partition_take(PgFlatPlacement::prepare(
            patch, {slot.basis, patch.reference_coordinates()}, limits, plan));
        const auto& source =
            partition_take(partition_take(patch.conditioning().reference_basis())->source())
                .partition;
        const auto volumes = partition_take(source.volumes());
        auto columns = buffer<core::Index>(patch.reference_coordinates().size(), plan);
        for (std::size_t j = 0; j < columns.size(); ++j)
            columns.values()[j] = partition_index(j);
        for (std::size_t j = 0; j < volumes.size(); ++j) {
            const auto state =
                partition_take(placement.gradient(patch, partition_index(j), limits, plan));
            const auto elastic = partition_take(integrate_pg_flat_original_elastic_action(
                patch, moments, law, state, nullptr, limits, plan));
            for (const auto& row : elastic.original_force.values())
                for (const auto& x : row)
                    if (x.lower.sign() || x.upper.sign())
                        partition_fail(FailureCode::Unsupported);
            const auto basis = partition_take(PgFlatOriginalBasisVolume::prepare(
                patch, state, columns.values(), limits, plan, &bw));
            const auto kernel =
                partition_take(PgFlatTangentMoments::prepare(moments, law, state, limits, plan));
            auto local = partition_take(kernel.assemble_native(basis, largest, limits, plan,
                                                               PgFlatTangentAssembly::Exact, &tw));
            if (local.entry_radius.sign())
                partition_fail(FailureCode::PrecisionUnresolved);
            partition_take(tangent.append(slot.first, slot.count, local.entries(), limits, plan));
            partition_take(tw.recycle(std::move(local)));
        }
    }
    return tangent;
}

double project(ReferenceArithmetic& math, const R& x) {
    const auto value = pg_flat_round_word(math, x);
    if (value == 0 && x.sign() != 0)
        partition_fail(FailureCode::PrecisionUnresolved);
    return value;
}

numerics::SparseReal matrix(const Problem& p, const PgFlatSparseTangent& tangent,
                            std::span<R> divisors) {
    auto& math = p.math;
    const auto pivots = p.chart.pivots();
    std::uint64_t capacity = 0;
    for (const auto& k : tangent.entries())
        capacity = partition_add(capacity, k.row == k.column ? 1 : 2);
    for (const auto pivot : pivots) {
        const auto row = partition_take(p.chart.original().row(pivot.original_row));
        capacity = partition_add(capacity, partition_mul(6, row.size()));
    }
    if (capacity > p.request.maximum_kkt_entries)
        partition_fail(FailureCode::ResourceExceeded);
    auto storage = buffer<numerics::Triplet>(capacity, math.plan);
    std::size_t used = 0;
    const auto pair = [&](core::Index i, core::Index j, double x) {
        storage.values()[used++] = {i, j, x};
        if (i != j)
            storage.values()[used++] = {j, i, x};
    };
    // Balance the constraint block against the largest SI stiffness entry.
    // A power of two changes the exponent without rounding the normalized row.
    double peak = 1;
    for (const auto& k : tangent.entries()) {
        const auto value = project(math, k.newtons_per_metre);
        peak = std::max(peak, std::abs(value));
        pair(k.row, k.column, value);
    }
    const auto weight = reference_binary64(math, std::ldexp(1., std::ilogb(peak)));
    for (std::size_t j = 0; j < pivots.size(); ++j) {
        const auto row = partition_take(p.chart.original().row(pivots[j].original_row));
        auto& maximum = divisors[j];
        for (const auto& term : row) {
            auto magnitude = math.abs(term.coefficient);
            if (math.compare(maximum, magnitude) < 0)
                maximum = std::move(magnitude);
        }
        if (!maximum.sign())
            partition_fail(FailureCode::RankUnresolved);
        maximum = math.div(maximum, weight);
        for (const auto& term : row) {
            const auto v = project(math, math.div(term.coefficient, maximum));
            for (std::size_t d = 0; d < 3; ++d)
                pair(partition_index(p.native + 3 * j + d), 3 * term.column + partition_index(d),
                     v);
        }
    }
    return partition_take(
        numerics::SparseReal::from_triplets(partition_index(p.order), partition_index(p.order),
                                            storage.values().first(used), math.plan, operation));
}

ls::Solution<double> solve(const Problem& p, const numerics::SparseReal& kkt) {
    auto& math = p.math;
    const auto& request = p.request;
    const auto& scales = request.scales;
    const auto n = partition_index(p.order);
    auto data = partition_take(numerics::DenseReal::zeroed({n, 1, n}, math.plan, operation));
    for (std::size_t j = 0; j < p.native; ++j)
        data.values()[j] = project(math, p.load.values[j / 3][j % 3]);
    const auto projected = partition_take(
        numerics::PrecisionBuffer<double>::binary64(std::move(data), request.load_generation));
    const ls::Rhs<double> rhs{projected, scales.context, request.rhs};
    const ls::SparseOperator op{kkt, scales.context};
    math.cancel();
    auto factors = partition_take(ls::SparsePrepared::prepare(
        op, scales, ls::SparseMethod::GeneralLu, request.linear_limits, math.plan));
    math.cancel();
    return partition_take(ls::solve_linear(op, rhs, scales, request.precision, request.accuracy,
                                           request.linear_limits, factors, math.plan));
}

PgFlatJointResponse recover(const Problem& p, const PgFlatSparseTangent& tangent,
                            core::PlannedBuffer<R> divisors, ls::Solution<double> solution) {
    auto& math = p.math;
    const auto& original = p.chart.original();
    const auto pivots = p.chart.pivots();
    auto u = buffer<V>(p.load.values.size(), math.plan),
         multipliers = buffer<V>(original.original_rows().size(), math.plan);
    for (std::size_t j = 0; j < p.native; ++j)
        u.values()[j / 3][j % 3] = pg_flat_correction_entry(solution.values(), j, math);
    for (std::size_t i = 0; i < pivots.size(); ++i) {
        auto& row = multipliers.values()[static_cast<std::size_t>(pivots[i].original_row)];
        for (std::size_t d = 0; d < 3; ++d) {
            const auto x = pg_flat_correction_entry(solution.values(), p.native + 3 * i + d, math);
            row[d] = math.div(math.neg(x), divisors.values()[i]);
        }
    }
    auto gap = partition_take(
        original.apply({original.layout(), u.values()}, math.limits, p.workspace, math.plan));
    for (const auto& row : gap.values())
        for (const auto& x : row)
            check_limit(math, x, p.request.maximum_gap_metres);
    auto reaction = partition_take(
        original.transpose(multipliers.values(), math.limits, p.workspace, math.plan));
    auto balance =
        partition_take(tangent.apply({p.load.identity, u.values()}, math.limits, math.plan));
    R external, internal, constraint;
    for (std::size_t i = 0; i < p.load.values.size(); ++i)
        for (std::size_t d = 0; d < 3; ++d) {
            const auto& x = u.values()[i][d];
            const auto& load = p.load.values[i][d];
            const auto& force = reaction.values()[i][d];
            auto& result = balance.values()[i][d];
            external = math.add(external, math.mul(x, load));
            internal = math.add(internal, math.mul(x, result));
            constraint = math.add(constraint, math.mul(x, force));
            result = math.sub(math.sub(result, load), force);
            check_limit(math, result, p.request.maximum_imbalance_newtons);
        }
    check_limit(math, constraint, p.request.maximum_constraint_work_joules);
    math.cancel();
    return {p.load.identity,        std::move(solution), std::move(divisors),  std::move(u),
            std::move(multipliers), std::move(reaction), std::move(gap),       std::move(balance),
            std::move(external),    std::move(internal), std::move(constraint)};
}
} // namespace

core::Result<PgFlatJointResponse>
solve_pg_flat_joint_response(const PgSparseChart& chart,
                             std::span<const PgConstraintPatchBinding> patches,
                             const PgShellElasticLaw& law, PgSparseChartInput load,
                             const PgFlatJointRequest& request, const PgReferenceLimits& limits,
                             core::Workspace& workspace, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatJointResponse> {
            try {
                ReferenceArithmetic math{limits, plan};
                const auto native = partition_mul(3, load.values.size());
                const auto order = partition_add(native, partition_mul(3, chart.pivots().size()));
                math.admit(partition_add(
                    reference_live_rationals,
                    partition_add(partition_mul(order, 6),
                                  partition_mul(6, chart.original().original_rows().size()))));
                const Problem p{chart, load, request, math, workspace, native, order};
                validate(p, patches);
                const auto tangent = assemble(p, patches, law);
                auto divisors = buffer<R>(chart.pivots().size(), plan);
                const auto kkt = matrix(p, tangent, divisors.values());
                auto answer = solve(p, kkt);
                return recover(p, tangent, std::move(divisors), std::move(answer));
            } catch (const PartitionAbort& failure) {
                return std::unexpected(
                    core::Failure{failure.failure.code, operation, failure.failure.details});
            }
        });
}
} // namespace uvlas::structure::detail
