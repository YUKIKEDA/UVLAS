#pragma once

#include "pg_flat_scaled_integer.hpp"

#include <uvlas/structure/pg_full_trace.hpp>

namespace uvlas::structure::detail {

// Sparse work for a single row. Cached upper terms are admitted separately.
// As wc, pc <= columns,
// 2*wc+pc extra integers fit the existing lift allowance: two work rows and
// the lower row retain at most 2*(2*wc+pc) integers. Their sum is at most
// 2*3*(columns+pc), and all this work expires before lifting.
struct PgScaledElimination {
    using Entry = PgTraceSparseEntry;
    struct Item {
        core::Index column{};
        Integer numerator;
    };
    core::PlannedBuffer<Item> first, second;
    core::PlannedBuffer<core::PlannedBuffer<Integer>> upper_numerators;

    ExactRational pivot_value;

    // The bound on retained terms covers all upper rows, even when a column
    // never appears in another input row. Reserve the extra limbs before use.
    bool prepare(ReferenceArithmetic& math, std::uint64_t wc, std::uint64_t pc, std::uint64_t fc) {
        const auto payload =
            partition_add(partition_mul(partition_mul(2, wc), sizeof(Item)),
                          partition_add(partition_mul(pc, sizeof(core::PlannedBuffer<Integer>)),
                                        partition_mul(fc, sizeof(Integer))));
        if (payload > math.plan.remaining_bytes())
            return false;
        constexpr auto limb = IntegerBackend::limb_bits;
        const auto cap = (math.limits.algebra.maximum_work_bits / limb - 2) * limb;
        const auto held = math.external_integer_payload(fc);
        if (!exact_rational_admission(math.leaf_limits, cap, held))
            return false;
        std::get<ExactEstimateAdmission>(math.leaf_limits.external_memory).bytes -= held;
        math.visit(partition_add(partition_mul(2, wc), pc));
        first = partition_take(math.plan.allocate<Item>(partition_index(wc), partition_operation));
        second = partition_take(math.plan.allocate<Item>(partition_index(wc), partition_operation));
        upper_numerators = partition_take(math.plan.allocate<core::PlannedBuffer<Integer>>(
            partition_index(pc), partition_operation));
        return true;
    }

    // False means the prospective integer work would exceed its bit allowance.
    // Keep the original sorted row intact for the ordinary rational path.
    template <class Upper>
    bool reduce(ReferenceArithmetic& math, std::span<Entry> row, std::size_t& size,
                std::span<Entry> lower, std::size_t& count, std::span<const core::Index> owners,
                Upper upper) {
        constexpr auto limb = IntegerBackend::limb_bits;
        const auto cap = (math.limits.algebra.maximum_work_bits / limb - 2) * limb;
        const auto denominator = [&](std::span<const Entry> terms, Integer& result) {
            Integer base = 1;
            for (const auto& item : terms) {
                math.visit(1);
                if (partition_add(rank_bits(base), item.coefficient.denominator_bits()) > cap)
                    return false;
                include_denominator(base, item.coefficient, math);
            }
            result = std::move(base);
            return true;
        };
        const auto fits = [&](const Integer& base, const Entry& term) {
            return partition_add(rank_bits(base), term.coefficient.numerator_bits()) <= cap;
        };
        Integer common;
        if (!denominator(row.first(size), common))
            return false;
        auto active = first.values().first(size);
        auto scratch = second.values();
        for (std::size_t i = 0; i < size; ++i) {
            math.visit(1);
            if (!fits(common, row[i]))
                return false;
            active[i] = {row[i].column, scale_native(common, row[i].coefficient, math)};
        }

        std::size_t used = 0;
        while (!active.empty()) {
            core::Index pivot = -1;
            const Item* selected = nullptr;
            for (const auto& term : active) {
                math.visit(1);
                const auto owner = owners[static_cast<std::size_t>(term.column)];
                if (owner >= 0 && (pivot < 0 || owner < pivot)) {
                    pivot = owner;
                    selected = &term;
                }
            }
            if (!selected)
                break;
            const auto index = static_cast<std::size_t>(pivot);
            const auto terms = upper(index);
            auto& cached = upper_numerators.values()[index];
            if (cached.size() == 0) {
                Integer base;
                if (!denominator(terms, base))
                    return false;
                for (const auto& term : terms) {
                    math.visit(1);
                    if (!fits(base, term))
                        return false;
                }
                cached = partition_take(math.plan.allocate<Integer>(partition_index(terms.size()),
                                                                    partition_operation));
                for (std::size_t i = 0; i < terms.size(); ++i)
                    cached.values()[i] = scale_native(base, terms[i].coefficient, math);
            }
            // A/common - m*(U/base) = (b*A-a*U)/(b*common), where
            // a/b = A[p]/U[p] in lowest terms with positive b. Keep the
            // original LU multiplier m, not this integer ratio.
            pivot_value = reduced_integer(selected->numerator, common, math, &pivot_value);
            // Published factors have moved out of lower. Recycle any
            // uncommitted multiplier left by a dependent or retried row.
            auto& slot = lower[used++];
            ExactFactory::retire(slot.coefficient);
            math.charge();
            slot = {pivot, partition_take(ExactFactory::quotient(
                               pivot_value, terms.front().coefficient, math.leaf_limits, math.plan,
                               slot.coefficient))};
            ExactFactory::retire(pivot_value);
            Integer a = selected->numerator;
            Integer b = cached.values().front();
            math.charge(3);
            Integer g = boost::multiprecision::gcd(rank_abs(a), rank_abs(b));
            if (b < 0)
                g = -g;
            a /= g;
            b /= g;
            if (partition_add(rank_bits(common), rank_bits(b)) > cap)
                return false;
            math.charge();
            common *= b;
            std::size_t i = 0, j = 0, written = 0;
            while (i < active.size() || j < terms.size()) {
                math.visit(1);
                const auto left =
                    i < active.size() && (j == terms.size() || active[i].column <= terms[j].column);
                const auto right =
                    j < terms.size() && (i == active.size() || terms[j].column <= active[i].column);
                const auto column = left ? active[i].column : terms[j].column;
                Integer result;
                if (left) {
                    if (partition_add(rank_bits(b), rank_bits(active[i].numerator)) >= cap)
                        return false;
                    math.charge();
                    result = b * active[i++].numerator;
                }
                if (right) {
                    const auto& term = cached.values()[j++];
                    if (partition_add(rank_bits(a), rank_bits(term)) >= cap)
                        return false;
                    math.charge(2);
                    result -= a * term;
                }
                if (result != 0) {
                    if (written == scratch.size())
                        partition_fail(core::FailureCode::ResourceExceeded);
                    scratch[written++] = {column, std::move(result)};
                }
            }
            active = scratch.first(written);
            scratch = used % 2 == 1 ? first.values() : second.values();
            // Amortize the common-factor scan over four eliminations. All
            // intermediate products still go through the bit checks above.
            if (used % 4 != 0 || active.empty())
                continue;
            // Drop factors common to every numerator and the denominator.
            Integer divisor = common;
            for (const auto& item : active) {
                if (divisor == 1)
                    break;
                math.charge();
                divisor = boost::multiprecision::gcd(divisor, rank_abs(item.numerator));
            }
            if (divisor != 1) {
                math.charge();
                common /= divisor;
                for (auto& item : active) {
                    math.charge();
                    item.numerator /= divisor;
                }
            }
        }
        for (std::size_t i = 0; i < active.size(); ++i) {
            math.visit(1);
            row[i] = {active[i].column, reduced_integer(std::move(active[i].numerator), common,
                                                        math, &row[i].coefficient)};
        }
        count = used;
        size = active.size();
        return true;
    }
};

} // namespace uvlas::structure::detail
