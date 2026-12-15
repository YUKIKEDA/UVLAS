#include "pg_flat_joint_response.hpp"

#include "pg_flat_correction.hpp"
#include "pg_flat_projection.hpp"
#include "pg_flat_sparse_tangent.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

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
    if (request.refinement) {
        const auto* retained = std::get_if<ls::RetainedPrecision>(&request.precision.returned);
        if (!retained || !request.precision.required_checks.empty())
            partition_fail(FailureCode::PrecisionUnsupported);
        const auto& next = *request.refinement;
        for (const auto g : {next.residual, next.correction})
            if (g == request.load_generation || g == retained->generation ||
                g == scales.context.cache.matrix)
                partition_fail(FailureCode::InvalidInput);
        if (next.rhs == request.rhs || next.residual == next.correction)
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
    // Two buffers for each accumulator, one incoming triangle and three
    // radii. If the full slot forecast does not fit, count the external
    // limbs of each immutable accumulator instead. Updated matrices always
    // retain the ordinary admission for arithmetic at maximum work width.
    const auto slots =
        partition_add(3, partition_add(partition_mul(2, total), partition_mul(3, largest)));
    const auto per = p.math.external_integer_payload(2);
    const auto bytes = std::get<ExactEstimateAdmission>(limits.algebra.external_memory).bytes;
    const auto capacity_fits = per <= bytes / slots;
    const auto frozen = [&](const PgFlatSparseTangent& matrix) {
        if (capacity_fits)
            return matrix.retained_rational_slots();
        p.math.visit(matrix.retained_rational_slots());
        const auto payload = partition_take(matrix.frozen_payload());
        return payload / per + (payload % per != 0);
    };
    const auto moments = partition_take(PgFlatMoments::prepare(limits, plan));
    const auto moment_slots = partition_add(moments.plane().size(), moments.depth().size());
    const auto with_retained = [&](std::uint64_t live) {
        auto available = limits;
        p.math.reserve_nested_rationals(available.algebra, partition_add(moment_slots, live));
        return available;
    };
    auto tangent = partition_take(PgFlatSparseTangent::prepare(
        p.load.identity, partition_index(p.load.values.size()), total, plan));
    auto tw =
        partition_take(PgFlatNativeTangentWorkspace::prepare(largest, with_retained(0), plan));
    auto bw = partition_take(PgFlatOriginalBasisWorkspace::prepare(with_retained(0), plan));
    PgFlatActionScratch action{plan};
    for (std::size_t i = 0; i < patches.size(); ++i) {
        const auto& patch = patches[i].patch;
        const auto& slot = layout[i];
        // Earlier patches occupy disjoint diagonal blocks. Keep them out
        // of the volume merges, retaining their budget until publication.
        const auto previous = frozen(tangent);
        auto block = partition_take(
            PgFlatSparseTangent::prepare(p.load.identity, slot.count, largest, plan));
        const auto placement = partition_take(PgFlatPlacement::prepare(
            patch, {slot.basis, patch.reference_coordinates()}, with_retained(previous), plan));
        const auto placed = partition_add(previous, placement.rational_slots());
        const auto& source =
            partition_take(partition_take(patch.conditioning().reference_basis())->source())
                .partition;
        const auto volumes = partition_take(source.volumes());
        auto columns = buffer<core::Index>(patch.reference_coordinates().size(), plan);
        for (std::size_t j = 0; j < columns.size(); ++j)
            columns.values()[j] = partition_index(j);
        for (std::size_t j = 0; j < volumes.size(); ++j) {
            auto local = [&] {
                const auto retained = frozen(block);
                // gradient admits its own placement. Only later calls need it reserved.
                const auto state = partition_take(
                    placement.gradient(patch, partition_index(j),
                                       with_retained(partition_add(previous, retained)), plan));
                const auto live =
                    partition_add(partition_add(placed, retained),
                                  partition_add(1, partition_mul(9, state.terms.size())));
                const auto available = with_retained(live);
                {
                    auto elastic = partition_take(integrate_pg_flat_original_elastic_action(
                        patch, moments, law, state, nullptr, available, plan, &action));
                    for (auto& row : elastic.original_force.values()) {
                        for (const auto& x : row)
                            if (x.lower.sign() || x.upper.sign())
                                partition_fail(FailureCode::Unsupported);
                        row = {};
                    }
                    action.retired_force = std::move(elastic.original_force);
                }
                auto basis = partition_take(PgFlatOriginalBasisVolume::prepare(
                    patch, state, columns.values(), available, plan, &bw));
                auto kernel = partition_take(PgFlatTangentMoments::prepare(
                    moments, law, state,
                    with_retained(partition_add(live, basis.retained_rational_slots())), plan,
                    PgFlatTangentAssembly::Exact, &tw));
                auto result = partition_take(kernel.assemble_native(
                    basis, largest, available, plan, PgFlatTangentAssembly::Exact, &tw));
                // The triangle owns its coefficients. No input survives the volume.
                partition_take(std::move(kernel).recycle_tables(tw));
                partition_take(std::move(basis).recycle(bw));
                return result;
            }();
            if (local.entry_radius.sign())
                partition_fail(FailureCode::PrecisionUnresolved);
            const auto count = local.used;
            partition_take(block.append_owned(0, slot.count, local, with_retained(placed), plan));
            // A consumed input can hold displaced entries beyond its new
            // zero length. recycle() only clears the remaining active prefix.
            if (local.used == 0) {
                p.math.visit(count);
                for (auto& entry : local.storage.values().first(count))
                    ExactFactory::retire(entry.newtons_per_metre);
            }
            partition_take(tw.recycle(std::move(local)));
        }
        if (patches.size() == 1)
            return block;
        // append admits the published tangent and all active input entries.
        // When measuring capacity, conservatively count the active input again.
        const auto spare = capacity_fits ? block.retained_rational_slots() - block.entries().size()
                                         : frozen(block);
        partition_take(
            tangent.append(slot.first, slot.count, block.entries(),
                           with_retained(partition_add(placement.rational_slots(), spare)), plan));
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
    // Bound |K| summed over both triangles, so the weight controls the
    // total force for all native coordinates of magnitude at most one.
    // Each projected entry and its transpose are counted separately.
    double total = 0;
    const auto add = [&](double value) {
        math.charge();
        total = std::nextafter(total + std::abs(value), std::numeric_limits<double>::infinity());
        if (!std::isfinite(total))
            partition_fail(FailureCode::PrecisionUnresolved);
    };
    for (const auto& k : tangent.entries()) {
        const auto value = project(math, k.newtons_per_metre);
        add(value);
        if (k.row != k.column)
            add(value);
        pair(k.row, k.column, value);
    }
    const int exponent = std::ilogb(std::max(1., total)) + 1;
    if (exponent >= std::numeric_limits<double>::max_exponent)
        partition_fail(FailureCode::PrecisionUnresolved);
    const auto weight = reference_binary64(math, std::ldexp(1., exponent));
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

// Start both solves in two words when the caller reserves a physical
// correction. The high word is rounded before the low residual is formed.
template <class Value>
numerics::PrecisionBuffer<double>
projected_rhs(const Problem& p, core::NumericalGeneration generation, const Value& value) {
    auto& math = p.math;
    const auto n = partition_index(p.order);
    auto hi = partition_take(numerics::DenseReal::zeroed({n, 1, n}, math.plan, operation));
    if (!p.request.refinement) {
        for (std::size_t j = 0; j < p.native; ++j)
            hi.values()[j] = project(math, value(j));
        return partition_take(
            numerics::PrecisionBuffer<double>::binary64(std::move(hi), generation));
    }
    auto lo = partition_take(numerics::DenseReal::zeroed({n, 1, n}, math.plan, operation));
    for (std::size_t j = 0; j < p.order; ++j) {
        const auto& exact = value(j);
        const auto high = project(math, exact);
        hi.values()[j] = high;
        lo.values()[j] = pg_flat_round_word(math, math.sub(exact, reference_binary64(math, high)));
    }
    return partition_take(
        numerics::PrecisionBuffer<double>::two_word(std::move(hi), std::move(lo), generation));
}

ls::Solution<double> solve(const Problem& p, const ls::SparseOperator& op,
                           ls::SparsePrepared& factors) {
    auto& math = p.math;
    const auto& request = p.request;
    const auto& scales = request.scales;
    const R zero;
    const auto projected =
        projected_rhs(p, request.load_generation, [&](std::size_t j) -> const R& {
            return j < p.native ? p.load.values[j / 3][j % 3] : zero;
        });
    const ls::Rhs<double> rhs{projected, scales.context, request.rhs};
    math.cancel();
    return partition_take(ls::solve_linear(op, rhs, scales, request.precision, request.accuracy,
                                           request.linear_limits, factors, math.plan));
}

struct State {
    PgFlatJointResponse::Field u, multipliers, reaction, gap, balance;
    R external, internal, constraint;
    bool accepted;
};
State recover(const Problem& p, const PgFlatSparseTangent& tangent, std::span<const R> divisors,
              const ls::Solution<double>& solution,
              const std::optional<ls::Solution<double>>& correction) {
    auto& math = p.math;
    const auto& original = p.chart.original();
    const auto pivots = p.chart.pivots();
    auto u = buffer<V>(p.load.values.size(), math.plan),
         multipliers = buffer<V>(original.original_rows().size(), math.plan);
    const auto entry = [&](std::size_t j) {
        auto x = pg_flat_correction_entry(solution.values(), j, math);
        if (correction)
            x = math.add(x, pg_flat_correction_entry(correction->values(), j, math));
        return x;
    };
    bool accepted = true;
    const auto check = [&](const R& value, const R& limit) {
        if (math.compare(math.abs(value), limit) > 0) {
            if (!p.request.refinement)
                partition_fail(FailureCode::PrecisionUnresolved);
            accepted = false;
        }
    };
    for (std::size_t j = 0; j < p.native; ++j)
        u.values()[j / 3][j % 3] = entry(j);
    for (std::size_t i = 0; i < pivots.size(); ++i) {
        auto& row = multipliers.values()[static_cast<std::size_t>(pivots[i].original_row)];
        for (std::size_t d = 0; d < 3; ++d) {
            const auto x = entry(p.native + 3 * i + d);
            row[d] = math.div(math.neg(x), divisors[i]);
        }
    }
    auto gap = partition_take(
        original.apply({original.layout(), u.values()}, math.limits, p.workspace, math.plan));
    for (const auto& row : gap.values())
        for (const auto& x : row)
            check(x, p.request.maximum_gap_metres);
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
            check(result, p.request.maximum_imbalance_newtons);
        }
    check(constraint, p.request.maximum_constraint_work_joules);
    math.cancel();
    return {std::move(u),        std::move(multipliers), std::move(reaction),
            std::move(gap),      std::move(balance),     std::move(external),
            std::move(internal), std::move(constraint),  accepted};
}

ls::Solution<double> refine(const Problem& p, const ls::SparseOperator& op,
                            ls::SparsePrepared& factors, std::span<const R> divisors,
                            const State& state, unsigned consumed) {
    auto& math = p.math;
    const auto& request = p.request;
    auto limits = request.linear_limits;
    if (!request.refinement || consumed >= limits.maximum_refinements)
        partition_fail(FailureCode::PrecisionUnresolved);
    limits.maximum_refinements -= 1 + consumed;
    const auto& next = *request.refinement;
    // Top rows: f + C^T lambda - K u. Bottom rows: -D^-1 C_s u.
    const auto pivots = p.chart.pivots();
    const auto projected = projected_rhs(p, next.residual, [&](std::size_t j) {
        if (j < p.native)
            return math.neg(state.balance.values()[j / 3][j % 3]);
        const auto i = (j - p.native) / 3;
        const auto& row = state.gap.values()[static_cast<std::size_t>(pivots[i].original_row)];
        return math.neg(math.div(row[(j - p.native) % 3], divisors[i]));
    });
    const ls::Rhs<double> rhs{projected, request.scales.context, next.rhs};
    const ls::Precision<double> precision{
        ls::RetainedPrecision{next.correction}, {}, request.precision.evaluator};
    math.cancel();
    return partition_take(ls::solve_linear(op, rhs, request.scales, precision, request.accuracy,
                                           limits, factors, math.plan));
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
                const ls::SparseOperator op{kkt, request.scales.context};
                math.cancel();
                auto factors = partition_take(ls::SparsePrepared::prepare(
                    op, request.scales, ls::SparseMethod::GeneralLu, request.linear_limits, plan));
                auto initial = solve(p, op, factors);
                std::optional<ls::Solution<double>> correction;
                auto state = recover(p, tangent, divisors.values(), initial, correction);
                if (!state.accepted) {
                    correction.emplace(refine(p, op, factors, divisors.values(), state,
                                              initial.certificate().refinements()));
                    state = {};
                    state = recover(p, tangent, divisors.values(), initial, correction);
                    if (!state.accepted)
                        partition_fail(FailureCode::PrecisionUnresolved);
                }
                return PgFlatJointResponse{p.load.identity,           std::move(initial),
                                           std::move(correction),     std::move(divisors),
                                           std::move(state.u),        std::move(state.multipliers),
                                           std::move(state.reaction), std::move(state.gap),
                                           std::move(state.balance),  std::move(state.external),
                                           std::move(state.internal), std::move(state.constraint)};
            } catch (const PartitionAbort& failure) {
                return std::unexpected(
                    core::Failure{failure.failure.code, operation, failure.failure.details});
            }
        });
}
} // namespace uvlas::structure::detail
