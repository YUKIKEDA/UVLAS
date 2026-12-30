#include "numeric/branch_rank.hpp"

#include <algorithm>
#include <limits>
#include <new>
#include <stdexcept>

namespace uvlas::numeric {
namespace {
using Q = boost::multiprecision::cpp_rational;
using Entry = ComparisonEntry;
struct Work {
    ComparisonLimits cap;
    const std::stop_token& stop;
    const ExecutionBudget* clock;
    void charge(std::uint64_t count = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (clock) {
            auto result = clock->inspect(stop);
            if (!result)
                throw result.error();
        }
        if (count > cap.actions)
            throw Code::ResourceExceeded;
        cap.actions -= count;
    }
    void check(const Q& q) const {
        if (boost::multiprecision::msb(denominator(q)) >= cap.input_bits ||
            (q != 0 && boost::multiprecision::msb(abs(numerator(q))) >= cap.input_bits))
            throw Code::ResourceExceeded;
    }
    void validate(const Entry& x) const {
        if (x.radius < 0)
            throw Code::InvalidInput;
        check(x.center);
        check(x.radius);
    }
};
bool nonzero_possible(const Entry& x) {
    return x.center != 0 || x.radius != 0;
}
Q clearance(const Entry& x) {
    return abs(x.center) - x.radius;
}
// Gaussian elimination of the interval family. Pivots exclude zero.
// Eliminated entries vanish by exact row equivalence for every member;
// an uncertain trailing block can lower the rank proof, never certify zero.
BranchRank eliminate(std::span<const Entry> state, std::span<const Entry> speed, Work& work) {
    const auto n = speed.size(), stride = n + 1, count = n * stride;
    // Four integers per interval, including allowance for limb growth.
    const auto each = work.cap.bytes / count;
    if (each < sizeof(Entry) || !work.cap.input_bits ||
        (work.cap.input_bits - 1) / 64 + 1 > (each - sizeof(Entry)) / 128)
        throw Code::ResourceExceeded;
    std::vector<Entry> rows;
    rows.reserve(count);
    for (std::size_t i = 0; i < n; ++i) {
        work.charge(stride);
        const auto row = state.subspan(i * n, n);
        for (const auto& x : row) {
            work.validate(x);
            rows.push_back(x);
        }
        rows.push_back(speed[i]);
    }
    auto at = [&](std::size_t i, std::size_t j) -> Entry& { return rows[i * stride + j]; };
    std::size_t k = 0;
    for (; k < n; ++k) {
        Q best{};
        std::size_t r = k, c = k;
        for (std::size_t i = k; i < n; ++i) {
            work.charge(n - k);
            for (std::size_t j = k; j < n; ++j) {
                const auto gap = clearance(at(i, j));
                if (gap > best) {
                    r = i;
                    c = j;
                    best = gap;
                }
            }
        }
        if (!best)
            break;
        work.charge(stride - k + n);
        for (std::size_t j = k; j <= n; ++j)
            std::swap(at(k, j), at(r, j));
        for (std::size_t i = 0; i < n; ++i)
            std::swap(at(i, k), at(i, c));
        const auto& pivot = at(k, k);
        for (std::size_t i = k + 1; i < n; ++i) {
            work.charge(stride - k);
            const auto& x = at(i, k);
            if (!nonzero_possible(x))
                continue;
            const Q ratio = x.center / pivot.center;
            const Q width = (x.radius + abs(ratio) * pivot.radius) / best;
            work.check(ratio);
            work.check(width);
            for (std::size_t j = k + 1; j <= n; ++j) {
                const auto& v = at(k, j);
                auto& y = at(i, j);
                y.radius += abs(ratio) * v.radius + width * (abs(v.center) + v.radius);
                y.center -= ratio * v.center;
                work.validate(y);
            }
            at(i, k) = {};
        }
    }
    std::size_t active_state{}, active_total{}, active_columns{};
    bool definite_speed = false, possible_speed = false;
    for (std::size_t i = k; i < n; ++i) {
        work.charge(2 * (n - k) + 1);
        bool row = false, column = false;
        for (std::size_t j = k; j < n; ++j) {
            row |= nonzero_possible(at(i, j));
            column |= nonzero_possible(at(j, i));
        }
        const auto& rhs = at(i, n);
        definite_speed |= clearance(rhs) > 0;
        possible_speed |= nonzero_possible(rhs);
        active_state += row;
        active_columns += column;
        active_total += row || nonzero_possible(rhs);
    }
    const RankRange a{k, k + std::min(active_state, active_columns)};
    const RankRange b{k + definite_speed,
                      k + std::min(active_total, active_columns + possible_speed)};
    auto kind = BranchKind::Unresolved;
    if (a.lower == n)
        kind = BranchKind::Regular;
    else if (b.upper < n)
        kind = BranchKind::MultipleDirections;
    else if (a.upper == n - 1 && b.lower == n)
        kind = BranchKind::FoldCandidate;
    work.charge(0);
    return {kind, a, b, {}};
}
} // namespace
Result<BranchRank> branch_rank(EigenStamp stamp, std::span<const Entry> state,
                               std::span<const Entry> speed, ComparisonLimits limits,
                               const std::stop_token& stop, const ExecutionBudget* clock) noexcept
    try {
    Work work{limits, stop, clock};
    work.charge(0);
    const auto n = speed.size();
    if (!n || state.size() / n != n || state.size() % n)
        throw Code::InvalidInput;
    if (n > limits.order || n > std::numeric_limits<std::size_t>::max() / (n + 1))
        throw Code::ResourceExceeded;
    for (const auto& entry : speed) {
        work.charge();
        work.validate(entry);
    }
    const auto op = VerifiedComparison::prepare(stamp, n, state, limits, stop, clock);
    if (op)
        return BranchRank{BranchKind::Regular, {n, n}, {n, n}, op->contraction()};
    if (op.error().code != Code::RankUnresolved && op.error().code != Code::PrecisionUnresolved)
        return std::unexpected(op.error());
    return eliminate(state, speed, work);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code code) {
    return std::unexpected(Failure(code, "branch.rank"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "branch.rank.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "branch.rank.size"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "branch.rank.arithmetic"));
}
} // namespace uvlas::numeric
