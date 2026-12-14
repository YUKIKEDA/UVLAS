#include "pg_flat_sparse_tangent.hpp"

#include "pg_reference_arithmetic.hpp"

#include <algorithm>

namespace uvlas::structure::detail {
namespace {
using Entry = PgFlatNativeStiffnessEntry;
using core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStructure;
constexpr std::uint64_t dimensions = 3;

auto key(const Entry& x, core::Index offset = 0) {
    return std::pair{x.column + offset, x.row + offset};
}

void verify_triangle(std::span<const Entry> addend, core::Index patch_order,
                     ReferenceArithmetic& math) {
    std::pair<core::Index, core::Index> last{-1, -1};
    for (const auto& entry : addend) {
        math.visit(1);
        if (entry.row < 0 || entry.column < entry.row || entry.column >= patch_order ||
            entry.newtons_per_metre.sign() == 0 || key(entry) <= last)
            partition_fail(FailureCode::InvalidInput);
        last = key(entry);
    }
}

core::Failure failure(const PartitionAbort& error) noexcept {
    return {error.failure.code, operation, error.failure.details};
}

std::uint64_t merge_capacity(std::span<const Entry> base, std::span<const Entry> addend,
                             core::Index offset, std::uint64_t limit, ReferenceArithmetic& math) {
    auto count = partition_add(base.size(), addend.size());
    std::size_t a = 0, b = 0;
    while (a < base.size() && b < addend.size()) {
        math.visit(1);
        const auto x = key(base[a]), y = key(addend[b], offset);
        if (x == y)
            --count;
        if (x <= y)
            ++a;
        if (y <= x)
            ++b;
    }
    // The sum can vanish where both inputs have the same key. Admission
    // uses the caller's cap, and merge_entries counts only nonzero results.
    return std::min(count, limit);
}

std::size_t merge_entries(std::span<const Entry> base, std::span<const Entry> addend,
                          core::Index offset, std::span<Entry> output, ReferenceArithmetic& math) {
    std::size_t size = 0;
    auto emit = [&](auto indices, ExactRational value) {
        if (value.sign() == 0)
            return;
        if (size == output.size())
            partition_fail(FailureCode::ResourceExceeded);
        output[size++] = {indices.second, indices.first, std::move(value)};
    };
    std::size_t a = 0, b = 0;
    while (a < base.size() && b < addend.size()) {
        math.visit(1);
        const auto x = key(base[a]), y = key(addend[b], offset);
        if (x < y) {
            emit(x, math.copy(base[a++].newtons_per_metre));
        } else if (y < x) {
            emit(y, math.copy(addend[b++].newtons_per_metre));
        } else {
            emit(x, math.add(base[a++].newtons_per_metre, addend[b++].newtons_per_metre));
        }
    }
    for (; a < base.size(); ++a) {
        math.visit(1);
        emit(key(base[a]), math.copy(base[a].newtons_per_metre));
    }
    for (; b < addend.size(); ++b) {
        math.visit(1);
        emit(key(addend[b], offset), math.copy(addend[b].newtons_per_metre));
    }
    return size;
}
} // namespace

core::Result<PgFlatSparseTangent> PgFlatSparseTangent::prepare(PgSparseChartIdentity chart,
                                                               core::Index triples,
                                                               std::uint64_t maximum_entries,
                                                               core::ResourcePlan&) noexcept {
    return core::guard_entry(
        operation, FailureCode::InvalidInput, {}, [&]() -> core::Result<PgFlatSparseTangent> {
            try {
                if (triples < 0)
                    partition_fail(FailureCode::InvalidInput);
                static_cast<void>(partition_index(
                    partition_mul(dimensions, static_cast<std::uint64_t>(triples))));
                static_cast<void>(partition_index(maximum_entries));
                return PgFlatSparseTangent{chart, triples, maximum_entries};
            } catch (const PartitionAbort& error) {
                return std::unexpected(failure(error));
            }
        });
}

core::Result<PgReferenceCallInfo>
PgFlatSparseTangent::append(core::Index first, core::Index triples, std::span<const Entry> addend,
                            const PgReferenceLimits& limits, core::ResourcePlan& memory,
                            const ExactRational& entry_radius) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgReferenceCallInfo> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (triples_ < 0)
                    partition_fail(FailureCode::StaleGeneration);
                if (first < 0 || triples < 0 || first > triples_ || triples > triples_ - first ||
                    entry_radius.sign() < 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto patch_order =
                    partition_index(partition_mul(dimensions, static_cast<std::uint64_t>(triples)));
                verify_triangle(addend, patch_order, math);
                const auto offset =
                    partition_index(partition_mul(dimensions, static_cast<std::uint64_t>(first)));
                const auto capacity =
                    merge_capacity(entries(), addend, offset, maximum_entries_, math);
                const auto scratch = std::max<std::uint64_t>(capacity, staging_.size());
                math.admit(partition_add(
                    reference_live_rationals,
                    partition_add(partition_add(entries_.size(), scratch), addend.size())));
                if (capacity > staging_.size()) {
                    // Only the private scratch is discarded if allocating a larger merge fails.
                    staging_ = {};
                    staging_ = partition_take(
                        memory.allocate<Entry>(partition_index(capacity), operation));
                }
                auto radius = math.add(entry_radius_, entry_radius);
                const auto size = merge_entries(entries(), addend, offset, staging_.values(), math);
                math.cancel();
                std::swap(entries_, staging_);
                used_ = size;
                entry_radius_ = std::move(radius);
                return math.info();
            } catch (const PartitionAbort& error) {
                return std::unexpected(failure(error));
            }
        });
}

core::Result<PgReferenceCallInfo> PgFlatSparseTangent::append_owned(
    core::Index first, core::Index triples, PgFlatNativeStiffnessTriangle& triangle,
    const PgReferenceLimits& limits, core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgReferenceCallInfo> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (triples_ < 0)
                    partition_fail(FailureCode::StaleGeneration);
                if (first < 0 || triples < 0 || first > triples_ || triples > triples_ - first ||
                    triangle.entry_radius.sign() < 0 || triangle.used > triangle.storage.size() ||
                    !std::cmp_less_equal(triangle.scalar_columns, triples))
                    partition_fail(FailureCode::InvalidInput);
                const auto order =
                    partition_index(partition_mul(dimensions, static_cast<std::uint64_t>(triples)));
                if (triangle.native_order != order)
                    partition_fail(FailureCode::InvalidInput);

                if (entries_.size() != 0 || staging_.size() != 0)
                    return append(first, triples, triangle.entries(), limits, memory,
                                  triangle.entry_radius);
                verify_triangle(triangle.entries(), order, math);
                if (triangle.used > maximum_entries_)
                    partition_fail(FailureCode::ResourceExceeded);
                math.admit(partition_add(reference_live_rationals,
                                         partition_add(triangle.storage.size(), triangle.used)));
                auto radius = math.add(entry_radius_, triangle.entry_radius);
                const auto offset =
                    partition_index(partition_mul(dimensions, static_cast<std::uint64_t>(first)));
                auto compact = partition_take(
                    memory.allocate<Entry>(partition_index(triangle.used), operation));
                for (std::size_t i = 0; i < compact.size(); ++i) {
                    math.visit(1);
                    const auto& entry = triangle.storage.values()[i];
                    compact.values()[i].row = entry.row + offset;
                    compact.values()[i].column = entry.column + offset;
                }
                math.cancel();
                for (std::size_t i = 0; i < compact.size(); ++i)
                    compact.values()[i].newtons_per_metre =
                        std::move(triangle.storage.values()[i].newtons_per_metre);
                entries_ = std::move(compact);
                used_ = std::exchange(triangle.used, 0);
                entry_radius_ = std::move(radius);
                return math.info();
            } catch (const PartitionAbort& error) {
                return std::unexpected(failure(error));
            }
        });
}

core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
PgFlatSparseTangent::apply(PgSparseChartInput direction, const PgReferenceLimits& limits,
                           core::ResourcePlan& memory) const noexcept {
    using Output = core::PlannedBuffer<PgCartesianExactPosition>;
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Output> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (triples_ < 0 || direction.identity != chart_)
                    partition_fail(FailureCode::StaleGeneration);
                if (!std::cmp_equal(direction.values.size(), triples_))
                    partition_fail(FailureCode::InvalidInput);
                const auto vectors = partition_mul(2 * dimensions, direction.values.size());
                math.admit(partition_add(
                    reference_live_rationals,
                    partition_add(partition_add(entries_.size(), staging_.size()), vectors)));
                auto output =
                    partition_take(memory.allocate<PgCartesianExactPosition>(triples_, operation));
                for (const auto& entry : entries()) {
                    math.visit(1);
                    const auto row = static_cast<std::size_t>(entry.row);
                    const auto column = static_cast<std::size_t>(entry.column);
                    auto accumulate = [&](std::size_t into, std::size_t from) {
                        const auto& direction_value =
                            direction.values[from / dimensions][from % dimensions];
                        if (direction_value.sign() == 0)
                            return;
                        auto& force = output.values()[into / dimensions][into % dimensions];
                        force = math.add(force, math.mul(entry.newtons_per_metre, direction_value));
                    };
                    accumulate(row, column);
                    if (row != column)
                        accumulate(column, row);
                }
                math.cancel();
                return output;
            } catch (const PartitionAbort& error) {
                return std::unexpected(failure(error));
            }
        });
}

} // namespace uvlas::structure::detail
