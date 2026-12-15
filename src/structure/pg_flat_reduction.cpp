#include "pg_flat_reduction.hpp"

#include "../numerics/owned_csc.hpp"
#include "pg_flat_column_scratch.hpp"
#include "pg_flat_elastic_action.hpp"
#include "pg_flat_placement.hpp"
#include "pg_flat_projection.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>

namespace uvlas::structure::detail {
namespace {
using R = ExactRational;
using Cartesian = PgCartesianExactPosition;
using core::FailureCode;
constexpr auto operation = core::Operation::AdvanceTrial;
constexpr std::uint64_t components = 3;

template <class T>
core::PlannedBuffer<T> allocate(core::ResourcePlan& plan, std::uint64_t size) {
    return partition_take(plan.allocate<T>(partition_index(size), operation));
}

R& scalar(std::span<Cartesian> vector, std::size_t index) {
    return vector[index / components][index % components];
}

double round_radius(ReferenceArithmetic& arithmetic, const R& value, R& rounded) {
    if (value.sign() == 0)
        return 0;
    const double nearest = pg_flat_round_word(arithmetic, value);
    rounded = reference_binary64(arithmetic, nearest, &rounded);
    const double upper = arithmetic.compare(rounded, value) < 0
                             ? std::nextafter(nearest, std::numeric_limits<double>::infinity())
                             : nearest;
    if (!std::isfinite(upper))
        partition_fail(FailureCode::PrecisionUnresolved);
    return upper;
}

// The projected center is temporary. Reuse its rational storage through
// |value - center| + uniform_radius, never the retained exact coefficient.
double projected_radius(ReferenceArithmetic& math, const R& value, double center,
                        const R& uniform_radius, R& scratch, R& rounded) {
    scratch = reference_binary64(math, center, &scratch);
    math.charge();
    scratch = partition_take(
        ExactFactory::difference(value, scratch, math.leaf_limits, math.plan, scratch));
    if (scratch.sign() < 0) {
        math.charge();
        scratch = partition_take(
            ExactFactory::difference({}, scratch, math.leaf_limits, math.plan, scratch));
    }
    math.charge();
    scratch = partition_take(
        ExactFactory::sum_or_copy(scratch, &uniform_radius, math.leaf_limits, math.plan, &scratch));
    const auto upper = round_radius(math, scratch, rounded);
    ExactFactory::retire(scratch);
    ExactFactory::retire(rounded);
    return upper;
}

// The chart acts identically on the three Cartesian lanes. Record each
// scalar basis support once, then form the Boolean pattern of J^T K J.
// Cancellation may remove entries but cannot introduce a new pair.
template <class Lift>
std::uint64_t pattern_capacity(std::span<const PgFlatNativeStiffnessEntry> entries,
                               std::uint64_t native, std::uint64_t free, std::uint64_t capacity,
                               const Lift& lift, ReferenceArithmetic& math) {
    if (entries.empty() || free == 0)
        return capacity;
    constexpr std::uint64_t width = 64;
    const auto words = partition_add(free, width - 1) / width;
    const auto rows = partition_mul(components * components, free);
    const auto buckets = partition_add(native, rows);
    // Do not build a dense bit mask for a small user-specified sparse cap.
    if (buckets > capacity / words)
        return capacity;
    auto storage = allocate<std::uint64_t>(math.plan, partition_mul(words, buckets));
    auto mask = storage.values();
    math.visit(mask.size());
    std::ranges::fill(mask, std::uint64_t{0});
    const auto block = [&](std::size_t i) { return mask.subspan(i * words, words); };
    lift(mask.first(native * words), words);
    const auto include = [&](std::size_t a, std::size_t b) {
        const auto left = block(a / components);
        const auto right = block(b / components);
        math.visit(words);
        for (std::size_t k = 0; k < words; ++k) {
            for (auto bits = left[k]; bits != 0; bits &= bits - 1) {
                const auto j = k * width + static_cast<unsigned>(std::countr_zero(bits));
                const auto row = j * components + a % components;
                auto target = block(native + row * components + b % components);
                math.visit(words);
                for (std::size_t w = 0; w < words; ++w)
                    target[w] |= right[w];
            }
        }
    };
    for (const auto& entry : entries) {
        const auto a = static_cast<std::size_t>(entry.row);
        const auto b = static_cast<std::size_t>(entry.column);
        if (a / components >= native || b / components >= native)
            partition_fail(FailureCode::InvalidInput);
        include(a, b);
        if (a != b)
            include(b, a);
    }
    const auto pattern = mask.subspan(native * words);
    math.visit(pattern.size());
    std::uint64_t count = 0;
    for (auto bits : pattern)
        count = partition_add(count, static_cast<unsigned>(std::popcount(bits)));
    return std::min(capacity, count);
}

class SparseColumns {
public:
    SparseColumns(core::ResourcePlan& plan, std::uint64_t order, std::uint64_t capacity,
                  std::uint64_t lower_capacity)
        : offsets_(allocate<core::Index>(plan, partition_add(order, 1))),
          rows_(allocate<core::Index>(plan, capacity)),
          values_(allocate<double>(plan, capacity)),
          radii_(allocate<double>(plan, capacity)),
          lower_ends_(allocate<core::Index>(plan, order)),
          lower_(allocate<R>(plan, lower_capacity)) {}

    [[nodiscard]] PgFlatLowerView completed(std::size_t column) const {
        return {offsets_.values().first(column + 1), rows_.values().first(count_),
                lower_.values().first(lower_count_), lower_ends_.values().first(column)};
    }

    void append(std::size_t column, std::span<Cartesian> reduced, const R& uniform_radius,
                std::span<const PgFlatResidualZeroProof> proofs, ReferenceArithmetic& arithmetic) {
        auto offsets = offsets_.values();
        auto rows = rows_.values();
        auto values = values_.values();
        auto radii = radii_.values();
        auto lower = lower_.values();
        const auto order = offsets.size() - 1;
        for (std::size_t row = 0; row < order; ++row) {
            arithmetic.charge();
            auto& value = scalar(reduced, row);
            if (!proofs.empty() && proofs[row].parity != PgFlatReflectionParity::Unknown &&
                proofs[column].parity != PgFlatReflectionParity::Unknown &&
                proofs[row].parity != proofs[column].parity) {
                // Reflection proves a zero in the physical operator, independent
                // of the dyadic center. Reject a contradictory enclosure.
                if (arithmetic.compare(arithmetic.abs(value), uniform_radius) > 0)
                    partition_fail(FailureCode::PrecisionUnresolved);
                continue;
            }
            std::size_t transpose_slot = 0;
            if (row < column) {
                const auto start = static_cast<std::size_t>(offsets[row]);
                const auto prior =
                    rows.subspan(start, static_cast<std::size_t>(offsets[row + 1]) - start);
                const auto i = std::lower_bound(prior.begin(), prior.end(), partition_index(column),
                                                [&](auto a, auto b) {
                                                    arithmetic.charge();
                                                    return a < b;
                                                });
                if (i != prior.end() && *i == partition_index(column)) {
                    transpose_slot = start + static_cast<std::size_t>(i - prior.begin());
                    // The lower entries form a suffix of each sorted CSC column.
                    const auto distance =
                        static_cast<std::size_t>(offsets[row + 1]) - transpose_slot;
                    const auto packed =
                        static_cast<std::size_t>(lower_ends_.values()[row]) - distance;
                    if (arithmetic.compare(lower[packed], value) != 0)
                        partition_fail(FailureCode::InvalidInput);
                } else if (value.sign() != 0 || uniform_radius.sign() != 0) {
                    partition_fail(FailureCode::InvalidInput);
                }
            }
            if (value.sign() == 0 && uniform_radius.sign() == 0)
                continue;
            if (count_ == rows.size())
                partition_fail(FailureCode::ResourceExceeded);
            rows[count_] = partition_index(row);
            if (row < column) {
                values[count_] = values[transpose_slot];
                radii[count_] = radii[transpose_slot];
            } else {
                if (lower_count_ == lower.size())
                    partition_fail(FailureCode::ResourceExceeded);
                const auto center = pg_flat_round_word(arithmetic, value);
                values[count_] = center;
                radii[count_] =
                    projected_radius(arithmetic, value, center, uniform_radius, error_, rounded_);
                // Retain the assembly limit checks even when the chart permits wider values.
                arithmetic.charge();
                lower[lower_count_++] = partition_take(ExactFactory::sum_or_copy(
                    value, nullptr, arithmetic.leaf_limits, arithmetic.plan, &value));
            }
            ++count_;
        }
        offsets[column + 1] = partition_index(count_);
        lower_ends_.values()[column] = partition_index(lower_count_);
    }

    numerics::SparseReal release_center() {
        const auto order = partition_index(offsets_.size() - 1);
        return partition_take(
            numerics::detail::OwnedCsc::take(count_, order, order, std::move(offsets_),
                                             std::move(rows_), std::move(values_), operation));
    }

    core::PlannedBuffer<double> release_radii() {
        return std::move(radii_);
    }

    [[nodiscard]] std::size_t lower_count() const noexcept {
        return lower_count_;
    }

    core::PlannedBuffer<R> release_original_lower() {
        return std::move(lower_);
    }

private:
    core::PlannedBuffer<core::Index> offsets_, rows_;
    core::PlannedBuffer<double> values_, radii_;
    core::PlannedBuffer<core::Index> lower_ends_;
    core::PlannedBuffer<R> lower_;
    R error_, rounded_;
    std::size_t lower_count_ = 0;
    std::size_t count_ = 0;
};

PgMaterialEnclosure reduced_rhs(std::span<const Cartesian> native_direction,
                                std::span<const PgShellCartesianEnclosure> residual,
                                ReferenceArithmetic& arithmetic) {
    // Kinematic columns are exact. For each signed coefficient use the
    // matching original force endpoint, then negate the work to form -J^T R0.
    R lower, upper;
    for (std::size_t row = 0; row < native_direction.size(); ++row) {
        for (std::size_t axis = 0; axis < components; ++axis) {
            arithmetic.charge();
            const auto& coefficient = native_direction[row][axis];
            const auto sign = coefficient.sign();
            if (sign == 0)
                continue;
            const auto& force = residual[row][axis];
            lower = arithmetic.sub(
                lower, arithmetic.mul(coefficient, sign > 0 ? force.upper : force.lower));
            upper = arithmetic.sub(
                upper, arithmetic.mul(coefficient, sign > 0 ? force.lower : force.upper));
        }
    }
    return {std::move(lower), std::move(upper)};
}

} // namespace

PgFlatReducedSystem PgFlatReducedSystem::reduce(
    const PgSparseChart& chart, PgFlatOriginalResidual original_residual,
    const PgFlatOriginalTangent& original_tangent, core::NumericalGeneration rhs_generation,
    const PgFlatReductionLimits& limits, core::Workspace& workspace, core::ResourcePlan& plan) {
    ReferenceArithmetic arithmetic{limits.assembly, plan};
    arithmetic.cancel();
    const auto chart_identity = partition_take(chart.identity());
    const auto originals = partition_take(chart.original().info());
    const auto native_count = original_residual.values.size();
    const auto free_count = chart.free_columns().size();
    const auto order = partition_mul(free_count, components);
    const auto order_index = partition_index(order);
    if (original_residual.chart != chart_identity)
        partition_fail(FailureCode::StaleGeneration);
    if (!std::cmp_equal(originals.columns, native_count) || !originals.common_cartesian)
        partition_fail(FailureCode::InvalidInput);
    if (order > limits.maximum_columns)
        partition_fail(FailureCode::ResourceExceeded);
    const auto capacity = std::min(limits.maximum_nonzeros, partition_mul(order, order));
    const auto lower_capacity =
        std::min(capacity, partition_mul(order, partition_add(order, 1)) / 2);
    const auto live_vectors = partition_mul(
        components, partition_add(partition_mul(native_count, 4), partition_mul(free_count, 4)));
    const auto live = partition_add(partition_add(live_vectors, lower_capacity),
                                    original_tangent.column_rationals());
    PgFlatColumnScratch scratch;
    arithmetic.admit(partition_add(reference_live_rationals, live));

    auto chart_budget = limits.chart_call;
    auto tangent_budget = limits.tangent_call;
    arithmetic.reserve_nested_rationals(chart_budget.algebra, live);
    arithmetic.reserve_nested_rationals(tangent_budget.algebra, live);
    // All layers honor the operation cancellation source.
    chart_budget.cancellation = limits.assembly.cancellation;
    tangent_budget.cancellation = limits.assembly.cancellation;

    auto rhs = allocate<PgMaterialEnclosure>(plan, order);
    auto high =
        partition_take(numerics::DenseReal::zeroed({order_index, 1, order_index}, plan, operation));
    auto low =
        partition_take(numerics::DenseReal::zeroed({order_index, 1, order_index}, plan, operation));
    for (const auto& triple : original_residual.values)
        for (const auto& force : triple)
            if (arithmetic.compare(force.lower, force.upper) > 0)
                partition_fail(FailureCode::InvalidInput);

    auto direction = allocate<Cartesian>(plan, free_count);
    const auto one = arithmetic.constant("1");
    const auto two = arithmetic.constant("2");
    const auto lift_unit = [&](std::size_t column) {
        // A homogeneous common-Cartesian chart is J_scalar tensor I_3.
        // The complete original-row check for x therefore proves the y and z
        // lifts too. Only the kinematic column moves, never its force or parity.
        const auto lane = column % components;
        if (lane != 0) {
            if (scratch.native.size() != native_count)
                partition_fail(FailureCode::InvalidInput);
            arithmetic.visit(native_count);
            for (auto& triple : scratch.native.values())
                std::swap(triple[lane - 1], triple[lane]);
            return std::move(scratch.native);
        }
        auto& unit = direction.values()[column / components][0];
        unit = arithmetic.copy(one);
        auto native = partition_take(chart.lift_impl({chart_identity, direction.values()}, {},
                                                     PgSparseChart::RhsKind::Zero, chart_budget,
                                                     workspace, plan, &scratch));
        unit = {};
        if (native.size() != native_count)
            partition_fail(FailureCode::InvalidInput);
        return native;
    };
    const auto finish_lift = [&](std::size_t column, PgFlatColumnScratch::Column&& native) {
        if (column % components == components - 1)
            PgFlatColumnScratch::recycle(scratch.native, std::move(native));
        else
            scratch.native = std::move(native);
    };
    PgFlatDirectionScratch directions{plan};
    const auto prove = [&](std::span<const Cartesian> native, bool classify_tangent) {
        auto proof_limits = arithmetic.limits;
        proof_limits.maximum_scalar_operations -= arithmetic.scalar_operations;
        proof_limits.maximum_partition_visits -= arithmetic.partition_visits;
        arithmetic.reserve_nested_rationals(proof_limits.algebra, partition_add(live, 4));
        const auto proof = partition_take(original_residual.zero_check->certify_zero_virtual_work(
            {chart_identity, native}, proof_limits, plan, classify_tangent, directions));
        arithmetic.charge(proof.work.scalar_operations);
        arithmetic.visit(proof.work.partition_visits);
        return proof;
    };

    const auto* native_radius = original_tangent.absolute_entry_radius();
    if (native_radius && native_radius->sign() < 0)
        partition_fail(FailureCode::InvalidInput);
    const bool bounded = native_radius && native_radius->sign() > 0;
    auto proofs = allocate<PgFlatResidualZeroProof>(
        plan, bounded && original_residual.zero_check ? order : 0);
    std::uint64_t odd = 0, even = 0;
    R uniform_radius;
    if (bounded) {
        R maximum_norm;
        for (std::size_t column = 0; column < rhs.size(); ++column) {
            arithmetic.visit(1);
            auto native = lift_unit(column);
            R norm;
            for (const auto& triple : native.values())
                for (const auto& word : triple) {
                    arithmetic.charge();
                    if (word.sign() != 0)
                        norm = word.sign() < 0 ? arithmetic.sub(norm, word)
                                               : arithmetic.add(norm, word);
                }
            if (arithmetic.compare(norm, maximum_norm) > 0)
                maximum_norm = std::move(norm);
            if (proofs.size() != 0) {
                auto& proof = proofs.values()[column];
                proof = prove(native.values(), true);
                odd += proof.parity == PgFlatReflectionParity::Odd;
                even += proof.parity == PgFlatReflectionParity::Even;
            }
            finish_lift(column, std::move(native));
        }
        uniform_radius = arithmetic.mul(*native_radius, arithmetic.square(maximum_norm));
    }
    // For an enclosure the radius can populate every absent position,
    // except opposite parities already proved to be physically orthogonal.
    const auto excluded = partition_mul(2, partition_mul(odd, even));
    const auto support = [&](std::span<std::uint64_t> rows, std::size_t words) {
        lift_support(chart, rows, words, arithmetic);
    };
    const auto slots =
        bounded ? std::min(capacity, partition_mul(order, order) - excluded)
                : pattern_capacity(original_tangent.exact_pattern(chart_identity, native_count),
                                   native_count, free_count, capacity, support, arithmetic);
    // Each off-diagonal lower entry consumes two CSC slots.
    const auto packed = std::min(lower_capacity, partition_add(slots, order) / 2);
    SparseColumns columns{plan, order, slots, packed};
    for (std::size_t column = 0; column < rhs.size(); ++column) {
        arithmetic.visit(1);
        auto native_direction = lift_unit(column);
        auto force = reduced_rhs(native_direction.values(), original_residual.values, arithmetic);
        if (original_residual.zero_check && force.lower.sign() <= 0 && force.upper.sign() >= 0 &&
            (force.lower.sign() != 0 || force.upper.sign() != 0)) {
            const auto proof = proofs.size() != 0 ? proofs.values()[column]
                                                  : prove(native_direction.values(), false);
            if (proof.exact_zero)
                force = {};
        }
        const auto midpoint = arithmetic.div(arithmetic.add(force.lower, force.upper), two);
        const auto nearest = pg_flat_round_word(arithmetic, midpoint);
        const auto remainder = arithmetic.sub(midpoint, reference_binary64(arithmetic, nearest));
        high.values()[column] = nearest;
        low.values()[column] = pg_flat_round_word(arithmetic, remainder);
        rhs.values()[column] = std::move(force);
        auto native_action = partition_take(original_tangent.apply_column(
            {chart_identity, native_direction.values()}, tangent_budget, plan, &scratch));
        if (native_action.size() != native_count)
            partition_fail(FailureCode::InvalidInput);
        scratch.lower = columns.completed(column);
        auto dual = partition_take(chart.transpose_impl({chart_identity, native_action.values()},
                                                        chart_budget, workspace, plan, &scratch));
        if (dual.independent_force.size() != free_count)
            partition_fail(FailureCode::InvalidInput);
        columns.append(column, dual.independent_force.values(), uniform_radius, proofs.values(),
                       arithmetic);
        finish_lift(column, std::move(native_direction));
        // Only the sparse action participates in this reduction's scratch protocol.
        if (scratch.inspected) {
            // Discard the old values and their dynamic limbs. The next grid
            // action can consume the charged slots after its integer sweep.
            for (auto& triple : native_action.values())
                for (auto& coefficient : triple)
                    ExactFactory::retire(coefficient);
            scratch.action = std::move(native_action);
        }
        PgFlatColumnScratch::recycle(scratch.reduced, std::move(dual.independent_force));
    }
    auto center = columns.release_center();
    auto projected = partition_take(numerics::PrecisionBuffer<double>::two_word(
        std::move(high), std::move(low), rhs_generation));
    core::PlannedBuffer<R> original_lower;
    std::optional<R> original_radius;
    if (limits.tangent_retention == PgFlatTangentRetention::OriginalEnclosure) {
        original_lower = columns.release_original_lower();
        original_radius.emplace(std::move(uniform_radius));
    }
    arithmetic.cancel();
    return {chart_identity,
            std::move(center),
            columns.release_radii(),
            std::move(projected),
            std::move(rhs),
            arithmetic.info(),
            std::move(original_lower),
            columns.lower_count(),
            std::move(original_radius)};
}
core::Result<PgFlatReducedSystem>
PgFlatReducedSystem::prepare(const PgSparseChart& chart, PgFlatOriginalResidual original_residual,
                             const PgFlatOriginalTangent& original_tangent,
                             core::NumericalGeneration rhs_generation,
                             const PgFlatReductionLimits& limits, core::Workspace& workspace,
                             core::ResourcePlan& plan) noexcept {
    return core::guard_entry(operation, FailureCode::PrecisionUnresolved, {},
                             [&]() -> core::Result<PgFlatReducedSystem> {
                                 try {
                                     return reduce(chart, original_residual, original_tangent,
                                                   rhs_generation, limits, workspace, plan);
                                 } catch (const PartitionAbort& error) {
                                     return std::unexpected(core::Failure{
                                         error.failure.code, operation, error.failure.details});
                                 }
                             });
}

core::Result<PgFlatReducedSystem>
PgFlatReducedSystem::with_restored_rhs(numerics::PrecisionBuffer<double>&& restored,
                                       const std::stop_token& stop) && noexcept {
    const auto fail = [](FailureCode code) {
        return std::unexpected(core::Failure{code, core::Operation::Recover});
    };
    if (stop.stop_requested())
        return fail(FailureCode::Cancelled);
    if (restored.generation() == projected_rhs_.generation())
        return fail(FailureCode::StaleGeneration);
    using Words = numerics::TwoWord<double>;
    const auto* actual = std::get_if<Words>(&restored.storage());
    const auto* expected = std::get_if<Words>(&projected_rhs_.storage());
    const auto count = original_rhs().size();
    if (!actual || !expected || count == 0 || restored.shape().columns != 1 ||
        !std::cmp_equal(restored.shape().rows, count) || actual->hi.values().size() < count ||
        actual->lo.values().size() < count || expected->hi.values().size() < count ||
        expected->lo.values().size() < count)
        return fail(FailureCode::CheckpointIncompatible);
    const auto word = [](double value) { return std::bit_cast<std::uint64_t>(value); };
    for (std::size_t i = 0; i < count; ++i) {
        if (stop.stop_requested())
            return fail(FailureCode::Cancelled);
        if (word(actual->hi.values()[i]) != word(expected->hi.values()[i]) ||
            word(actual->lo.values()[i]) != word(expected->lo.values()[i]))
            return fail(FailureCode::CheckpointIncompatible);
    }
    projected_rhs_ = std::move(restored);
    return std::move(*this);
}

} // namespace uvlas::structure::detail
