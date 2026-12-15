#include "pg_flat_sparse_tangent.hpp"

#include "exact_polynomial_detail.hpp"
#include "pg_flat_column_scratch.hpp"
#include "pg_flat_scaled_integer.hpp"
#include "pg_reference_arithmetic.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::structure::detail {
namespace {
using Entry = PgFlatNativeStiffnessEntry;
using core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStructure;
constexpr std::uint64_t dimensions = 3;

// Form a common denominator for the immutable tangent once per reduction,
// then accumulate both halves of K*x as integers and normalize once per row.
bool grid_action(std::span<const Entry> entries, PgSparseChartInput x,
                 std::span<PgCartesianExactPosition> output, PgFlatColumnScratch& scratch,
                 ReferenceArithmetic& math) {
    constexpr auto limb = IntegerBackend::limb_bits;
    const auto cap = (math.limits.algebra.maximum_work_bits / limb - 2) * limb;
    if (!scratch.inspected) {
        scratch.inspected = true;
        for (const auto& entry : entries) {
            math.visit(1);
            const auto& value = entry.newtons_per_metre;
            if (partition_bits(value) > math.limits.algebra.maximum_value_bits ||
                partition_add(rank_bits(scratch.denominator), value.denominator_bits()) > cap) {
                // Unrelated large denominators may fit only the rational path.
                scratch.denominator = 0;
                break;
            }
            include_denominator(scratch.denominator, value, math);
            scratch.numerator_bits = std::max(scratch.numerator_bits, value.numerator_bits());
        }
    }
    if (scratch.denominator == 0)
        return false;
    Integer common = 1;
    std::uint64_t bits = 0;
    for (const auto& triple : x.values)
        for (const auto& value : triple) {
            if (partition_bits(value) > math.limits.algebra.maximum_value_bits ||
                partition_add(rank_bits(common), value.denominator_bits()) > cap)
                return false;
            include_denominator(common, value, math);
            bits = std::max(bits, value.numerator_bits());
        }
    const auto count = partition_mul(dimensions, output.size());
    const auto width = partition_add(
        partition_add(rank_bits(common), bits),
        partition_add(scratch.numerator_bits,
                      partition_add(rank_bits(scratch.denominator), partition_log(count))));
    if (width > cap)
        return false;
    if (scratch.rows.size() == 0)
        scratch.rows = partition_take(
            math.plan.allocate<PgFlatColumnScratch::Row>(partition_index(count), operation));
    auto rows = scratch.rows.values();
    for (std::size_t i = 0; i < rows.size(); ++i) {
        rows[i].direction = scale_native(common, x.values[i / dimensions][i % dimensions], math);
        rows[i].sum = 0;
    }
    for (const auto& entry : entries) {
        math.visit(1);
        auto& a = rows[static_cast<std::size_t>(entry.row)];
        auto& b = rows[static_cast<std::size_t>(entry.column)];
        if (a.direction == 0 && b.direction == 0)
            continue;
        const auto& value = entry.newtons_per_metre;
        const auto coefficient = scale_native(scratch.denominator, value, math);
        if (b.direction != 0) {
            math.charge(2);
            a.sum += coefficient * b.direction;
        }
        if (entry.row != entry.column && a.direction != 0) {
            math.charge(2);
            b.sum += coefficient * a.direction;
        }
    }
    common *= scratch.denominator;
    // Support can move between axes. Redistribute retired slots from zero
    // rows before overwriting any row. The cursor never scans a row twice.
    const auto slot = [&](std::size_t i) -> ExactRational& {
        return output[i / dimensions][i % dimensions];
    };
    std::size_t spare = 0;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        math.visit(1);
        if (rows[i].sum == 0 || slot(i).sign() != 0)
            continue;
        while (spare < rows.size() && (rows[spare].sum != 0 || slot(spare).sign() == 0)) {
            math.visit(1);
            ++spare;
        }
        if (spare == rows.size())
            break;
        slot(i) = std::move(slot(spare));
        ++spare;
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
        slot(i) = reduced_integer(std::move(rows[i].sum), common, math, &slot(i));
        rows[i] = {};
    }
    return true;
}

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
// The union of both patterns fits in base. Stage all overlapping sums in
// the consumed input, then publish backwards. At each step the number of
// remaining union keys is at least the number of unread base entries.
std::size_t consume_union(std::span<Entry> base, std::size_t used, std::span<Entry> incoming,
                          ReferenceArithmetic& math) {
    struct RetireInput {
        std::span<Entry> entries;
        ~RetireInput() {
            for (auto& item : entries)
                ExactFactory::retire(item.newtons_per_metre);
        }
    };
    const RetireInput clear{incoming};
    ExactRational scratch;
    auto count = used;
    std::size_t cursor = 0;
    for (auto& next : incoming) {
        math.visit(1);
        while (cursor < used && key(base[cursor]) < key(next)) {
            math.visit(1);
            ++cursor;
        }
        if (cursor == used || key(base[cursor]) != key(next)) {
            ++count;
            continue;
        }
        math.charge();
        auto& value = next.newtons_per_metre;
        auto sum = partition_take(ExactFactory::sum_or_copy(base[cursor].newtons_per_metre, &value,
                                                            math.leaf_limits, math.plan, &scratch));
        scratch = std::move(value);
        value = std::move(sum);
        ++cursor;
    }
    if (count > base.size())
        partition_fail(FailureCode::InvalidInput);
    math.visit(partition_mul(2, count));
    math.cancel();
    auto a = used;
    auto b = incoming.size();
    for (auto pos = count; pos > 0; --pos) {
        auto& dest = base[pos - 1];
        if (b == 0 || (a > 0 && key(base[a - 1]) > key(incoming[b - 1]))) {
            --a;
            if (a != pos - 1)
                dest = std::move(base[a]);
        } else {
            auto& item = incoming[--b];
            if (a > 0 && key(base[a - 1]) == key(item))
                --a;
            std::swap(dest, item);
        }
    }
    std::size_t nonzero = 0;
    for (std::size_t i = 0; i < count; ++i)
        if (base[i].newtons_per_metre.sign() != 0) {
            if (i != nonzero)
                base[nonzero] = std::move(base[i]);
            ++nonzero;
        }
    return nonzero;
}
} // namespace

core::Result<std::uint64_t> PgFlatSparseTangent::frozen_payload() const noexcept {
    return core::guard_entry(
        operation, FailureCode::InvalidInput, {}, [&]() -> core::Result<std::uint64_t> {
            try {
                auto bytes = partition_retained(entry_radius_);
                for (const auto& buffer : {entries_.values(), staging_.values()})
                    for (const auto& entry : buffer)
                        bytes = partition_add(bytes, partition_retained(entry.newtons_per_metre));
                return bytes;
            } catch (const PartitionAbort& error) {
                return std::unexpected(failure(error));
            }
        });
}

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
                detach();
                std::swap(entries_, staging_);
                used_ = size;
                entry_radius_ = std::move(radius);
                return math.info();
            } catch (const PartitionAbort& error) {
                return std::unexpected(failure(error));
            }
        });
}

void PgFlatSparseTangent::Workspace::revoke() noexcept {
    if (issued_)
        issued_->origin_ = nullptr;
    issued_ = nullptr;
}

void PgFlatSparseTangent::detach() noexcept {
    if (origin_)
        origin_->revoke();
}

void PgFlatSparseTangent::transfer_origin(PgFlatSparseTangent& other) noexcept {
    origin_ = std::exchange(other.origin_, nullptr);
    if (origin_)
        origin_->issued_ = this;
}

void PgFlatSparseTangent::Workspace::retire(PgFlatSparseTangent& tangent) noexcept {
    if (issued_ != &tangent)
        return;
    revoke();
    spare_ = std::move(tangent.entries_);
    for (auto& item : spare_.values())
        ExactFactory::retire(item.newtons_per_metre);
    tangent.used_ = 0;
    tangent.triples_ = -1;
    tangent.entry_radius_ = {};
}

core::Result<PgReferenceCallInfo> PgFlatSparseTangent::append_owned(
    core::Index first, core::Index triples, PgFlatNativeStiffnessTriangle& triangle,
    const PgReferenceLimits& limits, core::ResourcePlan& memory, Workspace* workspace) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgReferenceCallInfo> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if ((workspace && &workspace->plan_ != &memory) ||
                    (origin_ && &origin_->plan_ != &memory))
                    partition_fail(FailureCode::InvalidInput);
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

                const auto rows = static_cast<std::uint64_t>(order);
                const bool full_patch = first == 0 && triples == triples_ && rows != 0 &&
                                        rows <= std::numeric_limits<std::uint32_t>::max() &&
                                        rows * (rows + 1) / 2 == triangle.storage.size() &&
                                        triangle.storage.size() <= maximum_entries_;
                if (full_patch && entries_.size() != 0 && staging_.size() == 0) {
                    verify_triangle(triangle.entries(), order, math);
                    if (entries_.size() < triangle.storage.size() &&
                        merge_capacity(entries(), triangle.entries(), 0, triangle.storage.size(),
                                       math) > entries_.size()) {
                        auto available = limits;
                        available.maximum_partition_visits -= math.partition_visits;
                        auto result = append(first, triples, triangle.entries(), available, memory,
                                             triangle.entry_radius);
                        if (result)
                            result->partition_visits += math.partition_visits;
                        return result;
                    }
                    math.admit(partition_add(
                        reference_live_rationals,
                        partition_add(retained_rational_slots(), triangle.storage.size())));
                    auto radius = math.add(entry_radius_, triangle.entry_radius);
                    auto input = triangle.storage.values().first(triangle.used);
                    triangle.used = 0;
                    used_ = consume_union(entries_.values(), used_, input, math);
                    entry_radius_ = std::move(radius);
                    return math.info();
                }
                if (entries_.size() != 0 || staging_.size() != 0)
                    return append(first, triples, triangle.entries(), limits, memory,
                                  triangle.entry_radius);
                verify_triangle(triangle.entries(), order, math);
                if (triangle.used > maximum_entries_)
                    partition_fail(FailureCode::ResourceExceeded);
                // For a dense first volume the whole triangle costs less
                // than two compact copies. Sparse and partial patches retain
                // compact storage. Always admit the radius before sizing it.
                math.admit(partition_add(reference_live_rationals,
                                         partition_add(triangle.storage.size(), triangle.used)));
                auto radius = math.add(entry_radius_, triangle.entry_radius);
                const auto offset =
                    partition_index(partition_mul(dimensions, static_cast<std::uint64_t>(first)));
                auto capacity = triangle.used;
                if (full_patch && triangle.used > triangle.storage.size() / 2 &&
                    ((workspace && workspace->spare_.size() == triangle.storage.size()) ||
                     triangle.storage.size() <= memory.remaining_bytes() / sizeof(Entry))) {
                    const auto previous = math.leaf_limits;
                    try {
                        math.leaf_limits = limits.algebra;
                        math.admit(partition_add(reference_live_rationals,
                                                 partition_mul(2, triangle.storage.size())));
                        capacity = triangle.storage.size();
                    } catch (const PartitionAbort& error) {
                        math.leaf_limits = previous;
                        if (error.failure.code != FailureCode::ResourceExceeded)
                            throw;
                    }
                }
                const bool reuse = workspace && workspace->spare_.size() == capacity;
                auto compact = reuse ? std::move(workspace->spare_)
                                     : partition_take(memory.allocate<Entry>(
                                           partition_index(capacity), operation));
                for (std::size_t i = 0; i < triangle.used; ++i) {
                    math.visit(1);
                    const auto& entry = triangle.storage.values()[i];
                    compact.values()[i].row = entry.row + offset;
                    compact.values()[i].column = entry.column + offset;
                }
                math.cancel();
                // Return retired coefficient slots to the volume builder, including
                // on a change from a compact exact to a dense bounded pattern.
                for (std::size_t i = 0; i < triangle.used; ++i) {
                    auto& incoming = triangle.storage.values()[i].newtons_per_metre;
                    std::swap(compact.values()[i].newtons_per_metre, incoming);
                    if (!reuse && workspace && i < workspace->spare_.size())
                        incoming = std::move(workspace->spare_.values()[i].newtons_per_metre);
                }
                detach();
                if (workspace && capacity != 0) {
                    workspace->revoke();
                    workspace->spare_ = {};
                    workspace->issued_ = this;
                    origin_ = workspace;
                }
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
    return apply_column(direction, limits, memory, nullptr);
}

core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
PgFlatSparseTangent::apply_column(PgSparseChartInput direction, const PgReferenceLimits& limits,
                                  core::ResourcePlan& memory,
                                  PgFlatColumnScratch* scratch) const noexcept {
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
                auto output = scratch && scratch->action.size() != 0
                                  ? std::move(scratch->action)
                                  : partition_take(memory.allocate<PgCartesianExactPosition>(
                                        triples_, operation));
                if (scratch && grid_action(entries(), direction, output.values(), *scratch, math)) {
                    math.cancel();
                    return output;
                }
                // A width fallback must start from zero, never retired slots.
                if (scratch)
                    for (auto& triple : output.values())
                        triple = {};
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
