#include "numeric/precision.hpp"

#include <bit>
#include <cfenv>
#include <cmath>
#include <limits>
#include <new>
#include <utility>

namespace uvlas::numeric {
namespace {
using Complex = std::complex<double>;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53);
bool supported() noexcept {
    const volatile double tiny = std::numeric_limits<double>::denorm_min();
    const volatile double normal = std::numeric_limits<double>::min();
    const volatile double half = .5;
    const volatile double generated = normal * half;
    const volatile double consumed = tiny * 0x1p52;
    return std::fegetround() == FE_TONEAREST &&
           std::bit_cast<std::uint64_t>(static_cast<double>(generated)) ==
               (std::uint64_t{1} << 51) &&
           consumed == normal;
}

int least_bit(double x) noexcept {
    const auto bits = std::bit_cast<std::uint64_t>(x);
    const int exponent = static_cast<int>((bits >> 52) & 2047U);
    const auto mantissa = bits & ((std::uint64_t{1} << 52) - 1);
    if (!exponent)
        return -1074 + std::countr_zero(mantissa);
    return exponent - 1075 + std::countr_zero(mantissa | (std::uint64_t{1} << 52));
}

// Call only with finite inputs, under the checked environment.
WordPair split_sum(double a, double b) noexcept {
    // FastTwoSum requires the larger magnitude first. Subtracting the
    // smaller operand from a rounded sum near max can otherwise overflow
    // even when the exact sum is representable by two finite words.
    if (std::abs(a) < std::abs(b))
        std::swap(a, b);
    const double s = a + b;
    return {s, b - (s - a)};
}
WordPair split_product(double a, double b) noexcept {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
}
bool lost_bit(double a, double b) noexcept {
    return a != 0 && b != 0 && least_bit(a) + least_bit(b) < -1074;
}

template <Scalar T>
bool finite(T x) noexcept {
    return std::isfinite(std::real(x)) && std::isfinite(std::imag(x));
}
template <Scalar T>
bool valid(const PrecisionBuffer<T>& value) noexcept {
    const auto shape = value.shape();
    const auto size = static_cast<std::size_t>(shape.columns * shape.stride);
    return value.high().size() == size && (!value.retained() || value.low().size() == size);
}
template <Scalar T>
bool compatible(const PrecisionBuffer<T>& a, const PrecisionBuffer<T>& x,
                const PrecisionBuffer<T>& b) noexcept {
    return valid(a) && valid(x) && valid(b) && a.shape().columns == x.shape().rows &&
           a.shape().rows == b.shape().rows && b.shape().columns == x.shape().columns;
}

template <Scalar T>
T low_at(const PrecisionBuffer<T>& value, std::size_t i) noexcept {
    return value.retained() ? value.low()[i] : T{};
}

WordPair corrected(double high, double low, double delta) noexcept {
    const auto first = split_sum(high, delta);
    const auto second = split_sum(low, first.lo);
    const auto third = split_sum(first.hi, second.hi);
    return split_sum(third.hi, third.lo + second.lo);
}

// Keep exact additions exact. A strictly positive lost low word forces
// one outward step, even when smaller than the ulp of the current bound.
double upward(double a, double b) noexcept {
    const auto sum = split_sum(a, b);
    return sum.lo > 0 ? std::nextafter(sum.hi, std::numeric_limits<double>::infinity()) : sum.hi;
}

struct Sum {
    double main{}, correction{}, loss{};
    void add(double x) noexcept {
        const auto a = split_sum(main, x);
        const auto b = split_sum(correction, a.lo);
        main = a.hi;
        correction = b.hi;
        loss = upward(loss, std::abs(b.lo));
    }
    void product(double a, double b) noexcept {
        const auto pair = split_product(a, b);
        add(pair.hi);
        add(pair.lo);
    }
    [[nodiscard]] Residual<double> finish() const noexcept {
        const auto s = split_sum(main, correction);
        return {s.hi, upward(std::abs(s.hi), upward(loss, std::abs(s.lo)))};
    }
};

template <Scalar T>
Result<Residual<T>> row(const PrecisionBuffer<T>& a, const PrecisionBuffer<T>& x,
                        const PrecisionBuffer<T>& b, Index i, Index j) noexcept {
    Sum re, im;
    const auto entry = static_cast<std::size_t>(i + j * b.shape().stride);
    for (const T v : {b.high()[entry], low_at(b, entry)}) {
        re.add(std::real(v));
        if constexpr (std::same_as<T, Complex>)
            im.add(v.imag());
    }
    for (Index k = 0; k < a.shape().columns; ++k) {
        const auto left = static_cast<std::size_t>(i + k * a.shape().stride);
        const auto right = static_cast<std::size_t>(k + j * x.shape().stride);
        for (const T u : {a.high()[left], low_at(a, left)})
            for (const T v : {x.high()[right], low_at(x, right)}) {
                if (lost_bit(std::real(u), std::real(v)))
                    return std::unexpected(Failure(Code::PrecisionUnresolved, "original_residual"));
                re.product(-std::real(u), std::real(v));
                if constexpr (std::same_as<T, Complex>) {
                    if (lost_bit(u.imag(), v.imag()) || lost_bit(u.real(), v.imag()) ||
                        lost_bit(u.imag(), v.real()))
                        return std::unexpected(
                            Failure(Code::PrecisionUnresolved, "original_residual"));
                    re.product(u.imag(), v.imag());
                    im.product(-u.real(), v.imag());
                    im.product(-u.imag(), v.real());
                }
            }
    }
    const auto r = re.finish();
    if constexpr (std::same_as<T, Complex>) {
        const auto s = im.finish();
        return Residual<T>{{r.value, s.value}, upward(r.upper, s.upper)};
    } else
        return r;
}

// Compute a lower bound on tolerance*scale in normalized coordinates.
// Direct multiplication could overflow, or underflow to zero.
bool within(double upper, double tolerance, double scale) noexcept {
    if (upper == 0)
        return true;
    if (tolerance == 0)
        return false;
    int et = 0, es = 0, eu = 0, ep = 0;
    const auto p = split_product(std::frexp(tolerance, &et), std::frexp(scale, &es));
    const double lower = p.lo < 0 ? std::nextafter(p.hi, 0.) : p.hi;
    const double threshold = std::frexp(lower, &ep);
    const double size = std::frexp(upper, &eu);
    const int exponent = et + es + ep;
    return eu < exponent || (eu == exponent && size <= threshold);
}
} // namespace

Result<WordPair> two_sum(double a, double b) noexcept {
    if (!supported())
        return std::unexpected(Failure(Code::PrecisionUnsupported, "two_sum"));
    if (!finite(a) || !finite(b) || !finite(a + b))
        return std::unexpected(Failure(Code::Nonfinite, "two_sum"));
    return split_sum(a, b);
}

Result<WordPair> two_product(double a, double b) noexcept {
    if (!supported())
        return std::unexpected(Failure(Code::PrecisionUnsupported, "two_product"));
    if (!finite(a) || !finite(b) || !finite(a * b))
        return std::unexpected(Failure(Code::Nonfinite, "two_product"));
    if (lost_bit(a, b))
        return std::unexpected(Failure(Code::PrecisionUnresolved, "two_product"));
    return split_product(a, b);
}

template <Scalar T>
PrecisionBuffer<T>::PrecisionBuffer(Shape shape, Generation generation, Storage storage) noexcept
    : shape_(shape), generation_(generation), data_(std::move(storage)) {}

template <Scalar T>
Result<PrecisionBuffer<T>> PrecisionBuffer<T>::make(Shape shape, Generation generation,
                                                    std::span<const T> high,
                                                    std::optional<std::span<const T>> low) noexcept
    try {
    if (shape.rows < 0 || shape.columns < 0 || shape.stride < shape.rows)
        return std::unexpected(Failure(Code::InvalidInput, "precision_shape"));
    if (shape.stride && shape.columns > std::numeric_limits<Index>::max() / shape.stride)
        return std::unexpected(Failure(Code::ResourceExceeded, "precision_shape"));
    const Index size = shape.columns * shape.stride;
    if (std::cmp_greater(size, std::vector<T>().max_size()))
        return std::unexpected(Failure(Code::ResourceExceeded, "precision_shape"));
    if (!std::cmp_equal(size, high.size()) || (low && high.size() != low->size()))
        return std::unexpected(Failure(Code::InvalidInput, "precision_size"));
    if (!std::ranges::all_of(high, finite<T>) || (low && !std::ranges::all_of(*low, finite<T>)))
        return std::unexpected(Failure(Code::Nonfinite, "precision_plane"));
    if (low)
        return PrecisionBuffer(shape, generation,
                               TwoWord<T>{{high.begin(), high.end()}, {low->begin(), low->end()}});
    return PrecisionBuffer(shape, generation, Binary64<T>{{high.begin(), high.end()}});
} catch (...) {
    return std::unexpected(Failure(Code::ResourceExceeded, "precision_storage"));
}

template <Scalar T>
std::span<const T> PrecisionBuffer<T>::high() const& noexcept {
    if (const auto* words = std::get_if<TwoWord<T>>(&data_))
        return words->hi;
    return std::get<Binary64<T>>(data_).hi;
}
template <Scalar T>
std::span<const T> PrecisionBuffer<T>::low() const& noexcept {
    if (const auto* words = std::get_if<TwoWord<T>>(&data_))
        return words->lo;
    return {};
}

template <Scalar T>
Result<PrecisionBuffer<T>> PrecisionBuffer<T>::add_correction(std::span<const T> delta,
                                                              Generation next) const noexcept try {
    if (next.value <= generation_.value || !valid(*this))
        return std::unexpected(Failure(Code::StaleGeneration, "add_correction"));
    if (!supported())
        return std::unexpected(Failure(Code::PrecisionUnsupported, "add_correction"));
    if (delta.size() != high().size())
        return std::unexpected(Failure(Code::InvalidInput, "add_correction"));
    if (!std::ranges::all_of(delta, finite<T>))
        return std::unexpected(Failure(Code::Nonfinite, "add_correction"));
    TwoWord<T> out{{high().begin(), high().end()}, std::vector<T>(high().size())};
    if (retained())
        std::ranges::copy(low(), out.lo.begin());
    if (shape_.rows)
        for (Index j = 0; j < shape_.columns; ++j)
            for (Index i = 0; i < shape_.rows; ++i) {
                const auto k = static_cast<std::size_t>(i + j * shape_.stride);
                const auto r =
                    corrected(std::real(out.hi[k]), std::real(out.lo[k]), std::real(delta[k]));
                if constexpr (std::same_as<T, Complex>) {
                    const auto s = corrected(out.hi[k].imag(), out.lo[k].imag(), delta[k].imag());
                    out.hi[k] = {r.hi, s.hi};
                    out.lo[k] = {r.lo, s.lo};
                } else {
                    out.hi[k] = r.hi;
                    out.lo[k] = r.lo;
                }
                if (!finite(out.hi[k]) || !finite(out.lo[k]))
                    return std::unexpected(Failure(Code::Nonfinite, "add_correction"));
            }
    return PrecisionBuffer(shape_, next, std::move(out));
} catch (...) {
    return std::unexpected(Failure(Code::ResourceExceeded, "add_correction"));
}

template <Scalar T>
Result<std::vector<Residual<T>>> original_residual(const PrecisionBuffer<T>& a,
                                                   const PrecisionBuffer<T>& x,
                                                   const PrecisionBuffer<T>& b) noexcept try {
    if (!supported())
        return std::unexpected(Failure(Code::PrecisionUnsupported, "original_residual"));
    if (!compatible(a, x, b))
        return std::unexpected(Failure(Code::InvalidInput, "original_residual"));
    std::vector<Residual<T>> out;
    const auto shape = b.shape();
    const auto size = shape.columns * shape.rows;
    if (std::cmp_greater(size, out.max_size()))
        return std::unexpected(Failure(Code::ResourceExceeded, "original_residual"));
    if (!size)
        return out;
    out.reserve(static_cast<std::size_t>(size));
    for (Index j = 0; j < shape.columns; ++j)
        for (Index i = 0; i < shape.rows; ++i) {
            const auto result = row(a, x, b, i, j);
            if (!result || !finite(result->value) || !finite(result->upper)) {
                auto failure =
                    result ? Failure(Code::Nonfinite, "original_residual") : result.error();
                failure.generation = x.generation();
                failure.component = i + j * shape.rows;
                return std::unexpected(failure);
            }
            out.push_back(*result);
        }
    return out;
} catch (...) {
    return std::unexpected(Failure(Code::ResourceExceeded, "original_residual"));
}

template <Scalar T>
QualifiedProjection<T>::QualifiedProjection(PrecisionBuffer<T> candidate,
                                            ConsumerId consumer) noexcept
    : candidate_(std::move(candidate)), consumer_(consumer) {}

template <Scalar T>
Result<QualifiedProjection<T>>
QualifiedProjection<T>::project_binary64(const PrecisionBuffer<T>& a, const PrecisionBuffer<T>& x,
                                         const PrecisionBuffer<T>& b, Generation next,
                                         std::span<const double> scales, double tolerance,
                                         ConsumerId consumer, const Verifier<T>& verify) noexcept
    try {
    if (!supported())
        return std::unexpected(Failure(Code::PrecisionUnsupported, "project_binary64"));
    if (next.value <= x.generation().value)
        return std::unexpected(Failure(Code::StaleGeneration, "project_binary64"));
    if (!compatible(a, x, b) || !std::cmp_equal(scales.size(), b.shape().rows) || tolerance < 0)
        return std::unexpected(Failure(Code::InvalidInput, "project_binary64"));
    if (!finite(tolerance) || !std::ranges::all_of(scales, finite<double>))
        return std::unexpected(Failure(Code::Nonfinite, "project_binary64"));
    if (!std::ranges::all_of(scales, [](double s) { return s > 0; }))
        return std::unexpected(Failure(Code::InvalidInput, "project_binary64"));
    std::vector<T> high(x.high().begin(), x.high().end());
    if (x.retained() && x.shape().rows)
        for (Index j = 0; j < x.shape().columns; ++j)
            for (Index i = 0; i < x.shape().rows; ++i) {
                const auto k = static_cast<std::size_t>(i + j * x.shape().stride);
                high[k] += x.low()[k];
            }
    auto candidate = PrecisionBuffer<T>::make(x.shape(), next, high);
    if (!candidate)
        return std::unexpected(candidate.error());
    const auto residual = original_residual(a, *candidate, b);
    if (!residual)
        return std::unexpected(residual.error());
    for (std::size_t k = 0; k < residual->size(); ++k)
        if (!within((*residual)[k].upper, tolerance, scales[k % scales.size()])) {
            Failure failure(Code::PrecisionUnresolved, "project_binary64");
            failure.generation = next;
            failure.component = static_cast<Index>(k);
            return std::unexpected(failure);
        }
    if (!verify)
        return std::unexpected(Failure(Code::PrecisionUnresolved, "projection_consumer"));
    const auto status = verify(x, *candidate, consumer);
    if (status == Verification::Unsupported)
        return std::unexpected(Failure(Code::PrecisionUnsupported, "projection_consumer"));
    if (status != Verification::Verified)
        return std::unexpected(Failure(Code::PrecisionUnresolved, "projection_consumer"));
    return QualifiedProjection(std::move(*candidate), consumer);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "project_binary64"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "projection_consumer"));
}

template class PrecisionBuffer<double>;
template class PrecisionBuffer<Complex>;
template class QualifiedProjection<double>;
template class QualifiedProjection<Complex>;
template Result<std::vector<Residual<double>>>
original_residual(const PrecisionBuffer<double>&, const PrecisionBuffer<double>&,
                  const PrecisionBuffer<double>&) noexcept;
template Result<std::vector<Residual<Complex>>>
original_residual(const PrecisionBuffer<Complex>&, const PrecisionBuffer<Complex>&,
                  const PrecisionBuffer<Complex>&) noexcept;
} // namespace uvlas::numeric
