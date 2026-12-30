#include "numeric/verified_comparison.hpp"

#include <algorithm>
#include <limits>
#include <new>
#include <stdexcept>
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

Result<VerifiedComparison> VerifiedComparison::prepare(EigenStamp stamp, std::size_t n,
                                                       std::span<const ComparisonEntry> entries,
                                                       ComparisonLimits cap,
                                                       const std::stop_token& stop,
                                                       const ExecutionBudget* clock) noexcept {
    return checked([&] {
        Work work{cap, stop, clock};
        work.charge();
        if (!n)
            throw Code::InvalidInput;
        if (n > cap.order || n > std::numeric_limits<std::size_t>::max() / n)
            throw Code::ResourceExceeded;
        if (entries.size() != n * n)
            throw Code::InvalidInput;
        work.reserve(n * n, 4 * sizeof(I));
        auto state = std::make_shared<State>();
        state->n = n;
        state->stamp = stamp;
        Matrix transposed(n * n), radius(n * n);
        auto& e = state->defect;
        auto& r = state->inverse;
        e.resize(n * n);
        r.resize(n * n);
        for (std::size_t i = 0; i < n; ++i) {
            work.charge(n);
            for (std::size_t j = 0; j < n; ++j) {
                const auto [c, w] = pack(entries[i * n + j], work);
                e[i * n + j] = transposed[j * n + i] = c;
                radius[j * n + i] = w;
            }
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
        work.reserve(n * n, 2 * sizeof(I));
        // Each result has a numerator of at most 1024 bits and a
        // denominator dividing 2^384. Allow for limb capacity growth.
        work.reserve(n, 5 * sizeof(I) + sizeof(Q) + 16 * 64);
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
