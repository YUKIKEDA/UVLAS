#include "numeric/verified_comparison.hpp"

#include <algorithm>
#include <atomic>
#include <limits>
#include <new>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace uvlas::numeric {
namespace {
using Q = boost::multiprecision::cpp_rational;
using I = boost::multiprecision::checked_int1024_t;
using Z = boost::multiprecision::cpp_int;
using Matrix = std::vector<I>;
constexpr unsigned bits = 192;
const I unit = I(1) << bits;
const I square = unit * unit;
struct Work {
    ComparisonLimits cap;
    const std::stop_token& stop;
    const ExecutionBudget* clock;
    std::uint64_t actions{}, bytes{};
    void charge(std::uint64_t count = 0) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (clock) {
            auto checked = clock->inspect(stop);
            if (!checked)
                throw checked.error();
        }
        if (count > cap.actions - actions)
            throw Code::ResourceExceeded;
        actions += count;
    }
    void reserve(std::size_t count, std::size_t stride) {
        if (count > (cap.bytes - bytes) / stride)
            throw Code::ResourceExceeded;
        bytes += count * stride;
    }
    void check(const Q& q) const {
        if (boost::multiprecision::msb(denominator(q)) >= cap.input_bits ||
            (q != 0 && boost::multiprecision::msb(abs(numerator(q))) >= cap.input_bits))
            throw Code::ResourceExceeded;
    }
};
template <class F>
auto checked(F evaluate) noexcept -> Result<decltype(evaluate())> {
    try {
        if constexpr (std::is_void_v<decltype(evaluate())>) {
            evaluate();
            return {};
        } else
            return evaluate();
    } catch (const Failure& failure) {
        return std::unexpected(failure);
    } catch (Code code) {
        return std::unexpected(Failure(code, "comparison"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "comparison.storage"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "comparison.size"));
    } catch (...) {
        return std::unexpected(Failure(Code::PrecisionUnresolved, "comparison.arithmetic"));
    }
}
// Floor for a signed center, ceiling for its nonnegative radius. Add
// another grid unit whenever the center had any discarded fraction.
std::pair<I, I> pack(const ComparisonEntry& entry, const Work& work) {
    work.check(entry.center);
    work.check(entry.radius);
    if (entry.radius < 0)
        throw Code::InvalidInput;
    auto scaled = [](const Q& value) {
        const Z a = abs(numerator(value)) << bits, b = denominator(value);
        const Z quotient = a / b;
        if (quotient != 0 && boost::multiprecision::msb(quotient) >= 1024)
            throw Code::PrecisionUnresolved;
        return std::pair{I(quotient), a % b != 0};
    };
    auto [c, gap] = scaled(entry.center);
    auto [w, tail] = scaled(entry.radius);
    if (entry.center < 0)
        c = -c - int(gap);
    return {c, w + int(tail) + int(gap)};
}
I floor_ratio(const I& a, const I& b) {
    const I q = a / b;
    return ((a < 0) != (b < 0) && q * b != a) ? I(q - 1) : q;
}
I floor_product(const I& x, const I& y) {
    const I value = x * y;
    if (value >= 0)
        return value >> bits;
    return -(((-value) + (unit - 1)) >> bits);
}
// Only a trial inverse. No conditioning or rounding assumption from
// elimination enters the independent defect calculation below.
void invert(Matrix& a, Matrix& r, std::size_t n, Work& work) {
    for (std::size_t i = 0; i < n; ++i)
        r[i * n + i] = unit;
    for (std::size_t j = 0; j < n; ++j) {
        work.charge(n);
        std::size_t p = j;
        for (auto i = j + 1; i < n; ++i)
            if (abs(a[i * n + j]) > abs(a[p * n + j]))
                p = i;
        const I pivot = a[p * n + j];
        if (!pivot)
            throw Code::RankUnresolved;
        for (auto* matrix : {&a, &r}) {
            work.charge(n);
            for (std::size_t k = 0; k < n; ++k) {
                auto& x = (*matrix)[j * n + k];
                if (j != p)
                    std::swap(x, (*matrix)[p * n + k]);
                x = floor_ratio(unit * x, pivot);
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            if (i == j)
                continue;
            const I factor = a[i * n + j];
            if (!factor)
                continue;
            for (auto* matrix : {&a, &r}) {
                work.charge(n);
                for (std::size_t k = 0; k < n; ++k)
                    (*matrix)[i * n + k] -= floor_product(factor, (*matrix)[j * n + k]);
            }
        }
    }
}
I ceil_nonnegative(const I& a, const I& b) {
    const I q = a / b;
    return q + int(q * b != a);
}
} // namespace
struct VerifiedComparison::State {
    EigenStamp stamp;
    std::size_t n;
    Matrix inverse, defect;
    I peak;
    Q ratio;
    std::uint64_t bytes, actions;
};
VerifiedComparison::VerifiedComparison(std::shared_ptr<const State> state) noexcept
    : state_(std::move(state)) {}
const Q& VerifiedComparison::contraction() const& noexcept {
    return state_->ratio;
}
std::uint64_t VerifiedComparison::preparation_bytes() const noexcept {
    return state_->bytes;
}
std::uint64_t VerifiedComparison::preparation_actions() const noexcept {
    return state_->actions;
}

Result<ComparisonPlan> comparison_plan(std::size_t order) noexcept {
    return checked([&] {
        if (!order)
            throw Code::InvalidInput;
        if (order > std::numeric_limits<std::size_t>::max() / order)
            throw Code::ResourceExceeded;
        constexpr auto max = std::numeric_limits<std::uint64_t>::max();
        const std::uint64_t n = order, size = n * n;
        // Ingestion and transpose, pivot search and normalization:
        // 5 n^2. Elimination: <= 2 n^2(n-1). Defect: 2 n^3.
        if (size > max / (4 * n + 3) || size > max / (4 * sizeof(I)))
            throw Code::ResourceExceeded;
        const auto retained = size * 2 * sizeof(I);
        // Result numerator <= 1024 bits, denominator divides 2^384;
        // include capacity growth in both variable-size limb arrays.
        constexpr auto per_row = 5 * sizeof(I) + sizeof(Q) + 16 * 64;
        if (n > (max - retained) / per_row)
            throw Code::ResourceExceeded;
        return ComparisonPlan{retained,           2 * retained, retained, retained + per_row * n,
                              (4 * n + 3) * size, 6 * size + n};
    });
}
struct ComparisonColumns::State {
    std::atomic_flag busy{};
    EigenStamp stamp;
    std::size_t n{}, next{};
    ComparisonLimits cap;
    std::uint64_t actions{};
    Matrix transposed, radius;
    struct Access {
        State& state;
        bool keep{};
        explicit Access(State& s) : state(s) {
            if (state.busy.test_and_set())
                throw Failure(Code::InvalidInput, "comparison.busy");
        }
        ~Access() {
            if (!keep) {
                Matrix{}.swap(state.transposed);
                Matrix{}.swap(state.radius);
            }
            state.busy.clear();
        }
    };
};
ComparisonColumns::ComparisonColumns(std::unique_ptr<State> state) noexcept
    : state_(std::move(state)) {}
ComparisonColumns::~ComparisonColumns() = default;
ComparisonColumns::ComparisonColumns(ComparisonColumns&&) noexcept = default;
ComparisonColumns& ComparisonColumns::operator=(ComparisonColumns&&) noexcept = default;
Result<ComparisonColumns> ComparisonColumns::start(EigenStamp stamp, std::size_t n,
                                                   ComparisonLimits cap,
                                                   const std::stop_token& stop,
                                                   const ExecutionBudget* clock) noexcept {
    return checked([&] {
        Work work{cap, stop, clock};
        work.charge();
        const auto plan = comparison_plan(n);
        if (!plan)
            throw plan.error();
        if (n > cap.order || !cap.input_bits || cap.bytes < plan->preparation_bytes ||
            cap.actions < (2 * n + 5) * n * n)
            throw Code::ResourceExceeded;
        auto s = std::make_unique<State>();
        s->stamp = stamp;
        s->cap = cap;
        s->n = n;
        s->transposed.resize(n * n);
        s->radius.resize(n * n);
        work.charge();
        return ComparisonColumns(std::move(s));
    });
}
Result<void> ComparisonColumns::append(std::size_t index, std::span<const ComparisonEntry> entries,
                                       const std::stop_token& stop,
                                       const ExecutionBudget* clock) noexcept {
    return ingest(index, entries, 1, stop, clock);
}
Result<void> ComparisonColumns::ingest(std::size_t index, std::span<const ComparisonEntry> entries,
                                       std::size_t stride, const std::stop_token& stop,
                                       const ExecutionBudget* clock) noexcept {
    return checked([&] {
        if (!state_)
            throw Code::InvalidInput;
        auto& s = *state_;
        State::Access access(s);
        const auto n = s.n;
        if (s.transposed.empty() || index >= n || index != s.next ||
            entries.size() != 1 + (n - 1) * stride)
            throw Code::InvalidInput;
        Work work{s.cap, stop, clock, s.actions};
        for (std::size_t i = 0; i < n; ++i) {
            work.charge(1);
            auto [center, width] = pack(entries[i * stride], work);
            s.transposed[index * n + i] = center;
            s.radius[index * n + i] = width;
        }
        work.charge();
        s.actions = work.actions;
        ++s.next;
        access.keep = true;
    });
}
Result<VerifiedComparison> ComparisonColumns::finish(const std::stop_token& stop,
                                                     const ExecutionBudget* clock) && noexcept {
    return checked([&] {
        if (!state_)
            throw Code::InvalidInput;
        auto& s = *state_;
        State::Access access(s);
        const auto n = s.n;
        if (s.transposed.empty() || s.next != n)
            throw Code::InvalidInput;
        Work work{s.cap, stop, clock, s.actions};
        work.charge();
        work.reserve(n * n, 4 * sizeof(I));
        const auto& transposed = s.transposed;
        const auto& radius = s.radius;
        auto state = std::make_shared<VerifiedComparison::State>();
        state->n = n;
        state->stamp = s.stamp;
        auto& e = state->defect;
        auto& r = state->inverse;
        e.resize(n * n);
        r.resize(n * n);
        for (std::size_t i = 0; i < n; ++i) {
            work.charge(n);
            for (std::size_t j = 0; j < n; ++j)
                e[i * n + j] = transposed[j * n + i];
        }
        invert(e, r, n, work);
        for (std::size_t i = 0; i < n; ++i) {
            I sum{};
            for (std::size_t j = 0; j < n; ++j) {
                work.charge(2 * n);
                I delta = i == j ? square : I(0), width{};
                for (std::size_t k = 0; k < n; ++k) {
                    delta -= r[i * n + k] * transposed[j * n + k];
                    width += abs(r[i * n + k]) * radius[j * n + k];
                }
                e[i * n + j] = abs(delta) + width;
                sum += e[i * n + j];
            }
            if (sum >= square)
                throw Failure(Code::PrecisionUnresolved, "comparison.contraction");
            state->peak = std::max(state->peak, sum);
        }
        state->ratio = Q(Z(state->peak), Z(square));
        state->bytes = work.bytes;
        state->actions = work.actions;
        work.charge();
        return VerifiedComparison(std::move(state));
    });
}
Result<VerifiedComparison> VerifiedComparison::prepare(EigenStamp stamp, std::size_t n,
                                                       std::span<const ComparisonEntry> entries,
                                                       ComparisonLimits cap,
                                                       const std::stop_token& stop,
                                                       const ExecutionBudget* clock) noexcept {
    if (!n)
        return std::unexpected(Failure(Code::InvalidInput, "comparison.order"));
    if (n > std::numeric_limits<std::size_t>::max() / n)
        return std::unexpected(Failure(Code::ResourceExceeded, "comparison.size"));
    if (entries.size() != n * n)
        return std::unexpected(Failure(Code::InvalidInput, "comparison.entries"));
    auto builder = ComparisonColumns::start(stamp, n, cap, stop, clock);
    if (!builder)
        return std::unexpected(builder.error());
    for (std::size_t j = 0; j < n; ++j) {
        const auto column = entries.subspan(j, 1 + (n - 1) * n);
        if (auto ok = builder->ingest(j, column, n, stop, clock); !ok)
            return std::unexpected(ok.error());
    }
    return std::move(*builder).finish(stop, clock);
}
Result<ComparisonBounds> VerifiedComparison::bound(EigenStamp live,
                                                   std::span<const ComparisonEntry> entries,
                                                   ComparisonLimits cap,
                                                   const std::stop_token& stop,
                                                   const ExecutionBudget* clock) const noexcept {
    return checked([&] {
        Work work{cap, stop, clock};
        work.charge();
        if (!state_ || live != state_->stamp)
            throw Code::StaleGeneration;
        const auto n = state_->n;
        if (entries.size() != n)
            throw Code::InvalidInput;
        if (n > cap.order)
            throw Code::ResourceExceeded;
        const auto plan = comparison_plan(n);
        if (!plan)
            throw plan.error();
        work.reserve(1, plan->bound_bytes);
        Matrix c(n), w(n), b(n), v(n), next(n);
        for (std::size_t i = 0; i < n; ++i) {
            work.charge(1);
            const auto pair = pack(entries[i], work);
            c[i] = pair.first;
            w[i] = pair.second;
        }
        for (std::size_t i = 0; i < n; ++i) {
            work.charge(2 * n);
            I sum{}, width{};
            for (std::size_t j = 0; j < n; ++j) {
                const auto& a = state_->inverse[i * n + j];
                sum += a * c[j];
                width += abs(a) * w[j];
            }
            b[i] = abs(sum) + width;
        }
        const I start =
            ceil_nonnegative(*std::max_element(b.begin(), b.end()) * square, square - state_->peak);
        std::fill(v.begin(), v.end(), start);
        for (unsigned pass = 0; pass < 4; ++pass) {
            for (std::size_t i = 0; i < n; ++i) {
                work.charge(n);
                I sum{};
                for (std::size_t j = 0; j < n; ++j)
                    sum += state_->defect[i * n + j] * v[j];
                next[i] = b[i] + ceil_nonnegative(sum, square);
                if (next[i] > v[i])
                    throw Code::PrecisionUnresolved;
            }
            if (pass < 3)
                v.swap(next);
        }
        ComparisonBounds out{{}, work.bytes, work.actions};
        out.absolute.reserve(n);
        for (const auto& value : v)
            out.absolute.emplace_back(Z(value), Z(square));
        work.charge();
        return out;
    });
}
} // namespace uvlas::numeric
