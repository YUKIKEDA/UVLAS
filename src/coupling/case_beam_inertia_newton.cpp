#include "case_beam_inertia_newton.hpp"

#include "aero/local_geometry_bounds_private.hpp"
#include "aero/p1_shared_kernel.hpp"
#include "case_beam_j1_rows.hpp"
#include "case_beam_loaded_startup.hpp"
#include "case_beam_weld.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_rank_storage.hpp"
#include "structure/pg_reference_polynomials.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <ranges>

namespace uvlas::coupling::detail {
namespace {
namespace sd = structure::detail;
namespace p1 = aero::detail::p1;
using core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStructure;

constexpr unsigned endpoint_bits = 384;
constexpr unsigned intermediate_bits = 768;
constexpr int fraction_bits = 144;
using Endpoint = sd::RankInteger<endpoint_bits>;
using Wide = sd::RankInteger<intermediate_bits>;

template <class Integer>
struct Cell {
    Integer low{};
    Integer high{};
};
using Interval = Cell<Endpoint>;
using RawCell = Cell<Wide>;

constexpr std::size_t degree = 64;
constexpr std::size_t pose_columns = degree + 1;
constexpr std::size_t twist_columns = 2 * degree + 1;
constexpr std::size_t wrench_columns = 4 * degree + 1;
constexpr std::size_t virtual_work_columns = 6 * degree + 1;
// Force persists in both phases. Material speed, acceleration and momentum
// occupy the largest phase alongside one 12-component, eight-coefficient pose.
constexpr std::size_t material_pose_intervals = std::size_t{12} * 8 * pose_columns;
constexpr std::size_t material_twist_intervals = 12 * twist_columns;
constexpr std::size_t material_wrench_intervals = 12 * wrench_columns;
// Centreline acceleration and its variation persist across virtual columns.
constexpr std::size_t working_intervals = 6 * pose_columns + material_wrench_intervals +
                                          material_pose_intervals + 3 * material_twist_intervals;
static_assert(working_intervals >= material_wrench_intervals + material_pose_intervals +
                                       material_twist_intervals + virtual_work_columns);

struct ArithmeticStop {
    FailureCode code;
};

struct Counter {
    std::stop_token stop;
    std::uint64_t limit;
    std::uint64_t operations = 0;

    void charge(std::uint64_t units = 1) {
        if (stop.stop_requested())
            throw ArithmeticStop{FailureCode::Cancelled};
        if (units > limit - operations)
            throw ArithmeticStop{FailureCode::ResourceExceeded};
        operations += units;
    }
};

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

template <class F>
auto guarded(F action) noexcept -> decltype(action()) {
    using Result = decltype(action());
    return core::guard_entry(operation, FailureCode::PrecisionUnresolved, {}, [&]() -> Result {
        try {
            return action();
        } catch (const core::Failure& failure) {
            return std::unexpected(failure);
        } catch (const ArithmeticStop& failure) {
            return std::unexpected(core::Failure{failure.code, operation});
        } catch (const p1::ArithmeticFailure& failure) {
            return std::unexpected(core::Failure{failure.code, operation});
        } catch (const sd::PartitionAbort& failure) {
            return std::unexpected(failure.failure);
        }
    });
}
Wide max_unsigned(unsigned bits) {
    const Wide high_bit = Wide{1} << (bits - 1);
    return (high_bit - 1) + high_bit;
}
bool bounded_product(const Wide& x, const Wide& y, const Wide& cap, Wide& out) {
    if (x != 0 && y > cap / x)
        return false;
    out = x * y;
    return true;
}
bool bounded_add(const Wide& x, const Wide& y, const Wide& cap, Wide& out) {
    if (x > cap || y > cap - x)
        return false;
    out = x + y;
    return true;
}
Wide magnitude(const Endpoint& value) {
    const Wide form{value};
    return form < 0 ? -form : form;
}
Wide floor_div(const Wide& value, const Wide& denominator) {
    if (value >= 0)
        return value / denominator;
    const Wide magnitude_value = -value;
    const Wide quotient = magnitude_value / denominator;
    return magnitude_value % denominator == 0 ? -quotient : -quotient - 1;
}
Wide ceil_div(const Wide& value, const Wide& denominator) {
    return -floor_div(-value, denominator);
}

struct Polynomial {
    std::span<const Interval> coefficients;
    Endpoint tail{};
};

struct Scratch {
    std::span<Interval> ordinary;
    std::span<RawCell> accumulators;
};

Wide coefficient_l1(const Polynomial& input, const Wide& cap, Counter& work) {
    Wide total{};
    for (const auto& interval : input.coefficients) {
        work.charge();
        const auto term = std::max(magnitude(interval.low), magnitude(interval.high));
        if (!bounded_add(total, term, cap, total))
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    }
    return total;
}

Polynomial multiply_polynomials(const Polynomial& lhs, const Polynomial& rhs, Scratch scratch,
                                Counter& work) {
    const auto entries = lhs.coefficients.size() + rhs.coefficients.size() - 1;
    const auto pair_count = lhs.coefficients.size() * rhs.coefficients.size();
    if (entries > scratch.ordinary.size() || entries > scratch.accumulators.size())
        throw ArithmeticStop{FailureCode::ResourceExceeded};
    work.charge(pair_count);
    const auto limit = max_unsigned(intermediate_bits);
    const Wide grid = Wide{1} << fraction_bits;
    const auto l1_left = coefficient_l1(lhs, limit, work);
    const auto l1_right = coefficient_l1(rhs, limit, work);
    const Wide left_tail{lhs.tail}, right_tail{rhs.tail};
    Wide coefficients, x, y, z, partial_tail, raw_tail;
    if (!bounded_product(l1_left, l1_right, limit, coefficients) ||
        !bounded_product(l1_left, right_tail, limit, x) ||
        !bounded_product(l1_right, left_tail, limit, y) ||
        !bounded_product(left_tail, right_tail, limit, z) ||
        !bounded_add(x, y, limit, partial_tail) || !bounded_add(partial_tail, z, limit, raw_tail))
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};

    // Bound every raw partial sum, conversion to the endpoint grid and tail.
    const auto tail = ceil_div(raw_tail, grid);
    Wide endpoint_bound;
    if (!bounded_add(ceil_div(coefficients, grid), Wide{entries}, limit, endpoint_bound) ||
        !bounded_add(endpoint_bound, tail, limit, endpoint_bound) ||
        endpoint_bound > max_unsigned(endpoint_bits))
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};

    const auto raw = scratch.accumulators.first(entries);
    std::ranges::fill(raw, RawCell{});
    for (std::size_t i = 0; i < lhs.coefficients.size(); ++i) {
        const Wide l{lhs.coefficients[i].low}, h{lhs.coefficients[i].high};
        for (std::size_t j = 0; j < rhs.coefficients.size(); ++j) {
            if (work.stop.stop_requested())
                throw ArithmeticStop{FailureCode::Cancelled};
            const Wide a{rhs.coefficients[j].low}, b{rhs.coefficients[j].high};
            const std::array values{l * a, l * b, h * a, h * b};
            const auto match = std::ranges::minmax_element(values);
            raw[i + j].low += *match.min;
            raw[i + j].high += *match.max;
        }
    }
    const auto ordinary = scratch.ordinary.first(entries);
    for (std::size_t i = 0; i < entries; ++i) {
        work.charge();
        ordinary[i] = {Endpoint{floor_div(raw[i].low, grid)},
                       Endpoint{ceil_div(raw[i].high, grid)}};
    }
    return {ordinary, Endpoint{tail}};
}
class Math {
public:
    explicit Math(Counter& counter) noexcept : work(counter) {}
    Counter& work;
    [[nodiscard]] Interval scalar(const Wide& n, const Wide& d = Wide{1}) const {
        work.charge();
        const Wide a = n * grid();
        return endpoints(floor_div(a, d), ceil_div(a, d));
    }
    [[nodiscard]] Interval add(const Interval& a, const Interval& b) const {
        work.charge();
        return endpoints(Wide{a.low} + Wide{b.low}, Wide{a.high} + Wide{b.high});
    }
    static Interval negate(const Interval& a) {
        return {-a.high, -a.low};
    }
    [[nodiscard]] Interval subtract(const Interval& a, const Interval& b) const {
        return add(a, negate(b));
    }
    [[nodiscard]] Interval product(const Interval& a, const Interval& b) const {
        work.charge();
        const Wide al{a.low}, ah{a.high}, bl{b.low}, bh{b.high};
        const auto values = std::array{al * bl, al * bh, ah * bl, ah * bh};
        const auto extrema = std::minmax_element(values.begin(), values.end());
        return endpoints(floor_div(*extrema.first, grid()), ceil_div(*extrema.second, grid()));
    }
    [[nodiscard]] Interval quotient(const Interval& a, const Interval& b) const {
        work.charge();
        if (b.low <= 0 && b.high >= 0)
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        const auto corner = [&](Wide n, Wide d) {
            n *= grid();
            if (d < 0) {
                n = -n;
                d = -d;
            }
            return endpoints(floor_div(n, d), ceil_div(n, d));
        };
        const std::array values{corner(Wide{a.low}, Wide{b.low}), corner(Wide{a.low}, Wide{b.high}),
                                corner(Wide{a.high}, Wide{b.low}),
                                corner(Wide{a.high}, Wide{b.high})};
        Endpoint low = values.front().low, high = values.front().high;
        for (const auto& item : values) {
            low = std::min(low, item.low);
            high = std::max(high, item.high);
        }
        return {low, high};
    }
    [[nodiscard]] Interval sqrt(const Interval& a) const {
        work.charge();
        if (a.low <= 0)
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        const Wide l = Wide{a.low} * grid(), h = Wide{a.high} * grid();
        const Wide lo = boost::multiprecision::sqrt(l), hi = boost::multiprecision::sqrt(h);
        return endpoints(lo, hi * hi == h ? hi : hi + 1);
    }
    [[nodiscard]] Interval widen(const Interval& a, const Wide& radius) const {
        work.charge();
        return endpoints(Wide{a.low} - radius, Wide{a.high} + radius);
    }
    static Wide grid() {
        return Wide{1} << fraction_bits;
    }

private:
    static Interval endpoints(const Wide& a, const Wide& b) {
        const auto cap = max_unsigned(endpoint_bits);
        if (a < -cap || b > cap)
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        return {Endpoint{a}, Endpoint{b}};
    }
};

constexpr unsigned time_a = 1, time_b = 2, direction = 4;
constexpr unsigned grades = 8;
using Jet = std::array<Interval, grades>;
template <class T, std::size_t M, std::size_t N>
using Matrix = std::array<std::array<T, N>, M>;
using Vector = std::array<Jet, 3>;
using Quat = std::array<Jet, 4>;
using Rot = Matrix<Jet, 3, 3>;
using Mat = Matrix<Jet, 4, 4>;

constexpr bool zero(const Interval& a) noexcept {
    return a.low == 0 && a.high == 0;
}
Jet constant(const Interval& value, unsigned mask = 0) {
    Jet r{};
    r[mask] = value;
    return r;
}

class JetMath {
public:
    explicit JetMath(Counter& counter) noexcept : s(counter) {}
    Math s;
    [[nodiscard]] Jet c(const Wide& n, const Wide& d = Wide{1}, unsigned mask = 0) const {
        return constant(s.scalar(n, d), mask);
    }
    [[nodiscard]] Jet add(const Jet& a, const Jet& b) const {
        Jet x;
        for (unsigned i = 0; i < grades; ++i)
            x[i] = s.add(a[i], b[i]);
        return x;
    }
    [[nodiscard]] Jet neg(const Jet& a) const {
        Jet r;
        for (unsigned i = 0; i < grades; ++i)
            r[i] = s.negate(a[i]);
        return r;
    }
    [[nodiscard]] Jet sub(const Jet& a, const Jet& b) const {
        return add(a, neg(b));
    }
    [[nodiscard]] Jet mul(const Jet& a, const Jet& b) const {
        Jet result{};
        for (unsigned mask = 0; mask < grades; ++mask) {
            for (unsigned left = 0; left < grades; ++left) {
                if ((left & mask) != left)
                    continue;
                const auto right = mask ^ left;
                if (!zero(a[left]) && !zero(b[right]))
                    result[mask] = s.add(result[mask], s.product(a[left], b[right]));
            }
        }
        return result;
    }
    [[nodiscard]] Jet times(const Jet& a, const Interval& b) const {
        Jet ret;
        for (unsigned k = 0; k < grades; ++k)
            ret[k] = zero(a[k]) ? Interval{} : s.product(a[k], b);
        return ret;
    }
    [[nodiscard]] Jet scale(const Jet& a, const Wide& numerator,
                            const Wide& denominator = Wide{1}) const {
        return times(a, s.scalar(numerator, denominator));
    }
    [[nodiscard]] Jet compose(Jet a, const std::array<Interval, 4>& taylor) const {
        a[0] = {};
        Jet r{};
        for (auto i = taylor.rbegin(); i != taylor.rend(); ++i)
            r = add(mul(r, a), constant(*i));
        return r;
    }
    [[nodiscard]] Jet inverse(const Jet& a) const {
        const auto b = s.quotient(s.scalar(1), a[0]);
        std::array<Interval, 4> coefficients{b};
        for (unsigned j = 1; j < coefficients.size(); ++j)
            coefficients[j] = s.negate(s.product(coefficients[j - 1], b));
        return compose(a, coefficients);
    }
    [[nodiscard]] Jet divide(const Jet& a, const Jet& b) const {
        return mul(a, inverse(b));
    }
    [[nodiscard]] Jet root(const Jet& a) const {
        std::array<Interval, 4> coefficients{s.sqrt(a[0])};
        for (unsigned j = 1; j < coefficients.size(); ++j) {
            const auto num = 3 - static_cast<int>(2 * j);
            coefficients[j] =
                s.quotient(s.product(coefficients[j - 1], s.scalar(num, 2 * j)), a[0]);
        }
        return compose(a, coefficients);
    }
    [[nodiscard]] Jet dot(const Vector& a, const Vector& b) const {
        Jet z{};
        for (unsigned i = 0; i < 3; ++i)
            z = add(z, mul(a[i], b[i]));
        return z;
    }
    [[nodiscard]] Jet squared_norm(const Vector& vector) const {
        auto result = dot(vector, vector);
        // The value is a sum of squares. Products of dependent intervals
        // around zero can otherwise admit a negative lower endpoint.
        result[0].low = std::max(result[0].low, Endpoint{});
        return result;
    }
    [[nodiscard]] Vector cross(const Vector& a, const Vector& b) const {
        Vector z;
        for (unsigned i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            z[i] = sub(mul(a[j], b[k]), mul(a[k], b[j]));
        }
        return z;
    }
    [[nodiscard]] Vector plus(const Vector& a, const Vector& b) const {
        return {add(a[0], b[0]), add(a[1], b[1]), add(a[2], b[2])};
    }
    [[nodiscard]] Vector act(const Jet& x, const Vector& a) const {
        return {mul(x, a[0]), mul(x, a[1]), mul(x, a[2])};
    }
    template <std::size_t N>
    [[nodiscard]] Matrix<Jet, N, N> product(const Matrix<Jet, N, N>& a,
                                            const Matrix<Jet, N, N>& b) const {
        Matrix<Jet, N, N> r{};
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j)
                for (std::size_t k = 0; k < N; ++k)
                    r[i][j] = add(r[i][j], mul(a[i][k], b[k][j]));
        return r;
    }

    template <std::size_t N>
    [[nodiscard]] Matrix<Jet, N, N> identity() const {
        Matrix<Jet, N, N> r{};
        for (std::size_t i = 0; i < N; ++i)
            r[i][i] = c(1);
        return r;
    }
    [[nodiscard]] Vector value(const Rot& a, const Vector& b) const {
        return {dot(a[0], b), dot(a[1], b), dot(a[2], b)};
    }
    [[nodiscard]] Rot skew(const Vector& a) const {
        const Jet z{};
        return {{{z, neg(a[2]), a[1]}, {a[2], z, neg(a[0])}, {neg(a[1]), a[0], z}}};
    }
};

Vector imaginary(const Quat& a) {
    return {a[1], a[2], a[3]};
}
Quat conjugate(const Quat& a, const JetMath& m) {
    return {a[0], m.neg(a[1]), m.neg(a[2]), m.neg(a[3])};
}
Quat product(const Quat& a, const Quat& b, const JetMath& m) {
    const auto v = imaginary(a), u = imaginary(b);
    const auto out = m.plus(m.plus(m.act(a[0], u), m.act(b[0], v)), m.cross(v, u));
    return {m.sub(m.mul(a[0], b[0]), m.dot(v, u)), out[0], out[1], out[2]};
}
Quat increment(const Vector& q, const JetMath& m) {
    const auto q2 = m.squared_norm(q);
    const auto out = m.act(m.sub(m.c(1, 2), m.scale(q2, 1, 48)), q);
    return {m.sub(m.c(1), m.scale(q2, 1, 8)), out[0], out[1], out[2]};
}
Rot rotation(const Quat& q, const JetMath& m) {
    const auto cross = m.skew(imaginary(q));
    const auto square = m.product(cross, cross);
    auto out = m.identity<3>();
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            out[i][j] = m.add(
                out[i][j], m.add(m.mul(m.scale(q[0], 2), cross[i][j]), m.scale(square[i][j], 2)));
    return out;
}
Rot transpose(const Rot& x) {
    Rot r;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            r[i][j] = x[j][i];
    return r;
}

Wide power(unsigned a, unsigned n) {
    Wide value = 1;
    for (unsigned i = 0; i < n; ++i)
        value *= a;
    return value;
}
Wide factorial(unsigned n) {
    Wide value = 1;
    for (unsigned i = 2; i <= n; ++i)
        value *= i;
    return value;
}
unsigned choose(unsigned n, unsigned k) {
    unsigned result = 1;
    for (unsigned i = 1; i <= k; ++i)
        result = result * (n + 1 - i) / i;
    return result;
}

enum class Series : std::uint8_t { atan_ratio, sinc, correction };
Jet series(const Jet& x, Series kind, const JetMath& m) {
    const bool atan = kind == Series::atan_ratio;
    const bool correction = kind == Series::correction;
    const unsigned n = atan ? 80U : 28U;
    const auto radius = atan ? m.s.scalar(181, 1000) : m.s.scalar(1);
    if (x[0].high > radius.high || x[0].low < -radius.high)
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    // Each first omitted Taylor coefficient, summed geometrically, is less
    // than a single grid unit. The independent fixture checks the tail bounds.
    std::array<Interval, 4> coefficient;
    for (unsigned k = 0; k < coefficient.size(); ++k) {
        Interval v{};
        for (unsigned i = n; i-- > k;) {
            Wide a{choose(i, k)};
            Wide b;
            if (atan) {
                b = 2 * i + 1;
            } else {
                a *= power(5, i);
                if (correction)
                    a *= 2 * (i + 1);
                b = factorial(2 * i + (correction ? 3U : 1U));
            }
            if (i % 2 != 0)
                a = -a;
            v = m.s.add(m.s.product(v, x[0]), m.s.scalar(a, b));
        }
        coefficient[k] = m.s.widen(v, Wide{1});
    }
    return m.compose(x, coefficient);
}

struct LogPose {
    Rot first_frame;
    Vector first_position, omega, translation;
};
Vector relative_rotation_log(const Quat& a, const Quat& b, const JetMath& m) {
    auto relative = product(conjugate(a, m), b, m);
    if (relative[0][0].high < 0)
        for (auto& component : relative)
            component = m.neg(component);
    const Interval x = m.s.scalar(1, 20'000);
    const auto x_sq = m.s.product(x, x), x3 = m.s.product(x, x_sq);
    const auto lower = m.s.subtract(x, m.s.quotient(x3, m.s.scalar(6)));
    const auto upper = m.s.add(lower, m.s.quotient(m.s.product(x3, x_sq), m.s.scalar(120)));
    if (relative[0][0].low <= upper.high)
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};

    const auto u = imaginary(relative);
    const auto one_w = m.add(m.c(1), relative[0]);
    const auto denom = m.add(one_w, m.root(m.scale(one_w, 2)));
    const auto s = m.divide(m.squared_norm(u), m.mul(denom, denom));
    return m.act(m.divide(m.scale(series(s, Series::atan_ratio, m), 8), denom), u);
}

LogPose from_endpoints(const Quat& a, const Quat& b, const Vector& x1, const Vector& x2,
                       const JetMath& m) {
    const auto omega = relative_rotation_log(a, b, m);
    const auto R = rotation(a, m);
    const auto d = m.value(transpose(R), m.plus(x2, m.act(m.c(-1), x1)));
    const auto first = m.cross(omega, d);
    const auto argument = m.scale(m.squared_norm(omega), 1, 20);
    const auto coeff = m.divide(series(argument, Series::correction, m),
                                m.scale(series(argument, Series::sinc, m), 4));
    const auto translation =
        m.plus(m.plus(d, m.act(m.c(-1, 2), first)), m.act(coeff, m.cross(omega, first)));
    return {R, x1, omega, translation};
}

enum class EndpointSeries : std::uint8_t {
    CosHalf,
    SincHalf,
    RightJacobianCross,
    RightJacobianSquare
};

Wide endpoint_series_denominator(unsigned k, EndpointSeries kind) {
    switch (kind) {
    case EndpointSeries::CosHalf:
        return power(4, k) * factorial(2 * k);
    case EndpointSeries::SincHalf:
        return 2 * power(4, k) * factorial(2 * k + 1);
    case EndpointSeries::RightJacobianCross:
        return factorial(2 * k + 2);
    case EndpointSeries::RightJacobianSquare:
        return factorial(2 * k + 3);
    }
    throw ArithmeticStop{FailureCode::InvalidInput};
}

Jet endpoint_series_jet(const Jet& x, EndpointSeries kind, const JetMath& math) {
    if (x[0].low < 0 || x[0].high > 10 * Math::grid())
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    std::array<Interval, 4> taylor;
    for (unsigned k = 0; k < taylor.size(); ++k) {
        Interval v;
        for (unsigned i = 28; i-- > k;) {
            Wide coefficient{choose(i, k)};
            if (i % 2 != 0)
                coefficient = -coefficient;
            const auto a = math.s.scalar(coefficient, endpoint_series_denominator(i, kind));
            v = math.s.add(a, math.s.product(v, x[0]));
        }
        // After 28 terms the tail, for each Taylor coefficient through order three
        // on squared-angle domain [0,10], is below one grid unit.
        taylor[k] = math.s.widen(v, Wide{1});
    }
    return math.compose(x, taylor);
}

Quat finite_rotation(const Vector& theta, const JetMath& math) {
    const auto square = math.squared_norm(theta);
    const auto vector =
        math.act(endpoint_series_jet(square, EndpointSeries::SincHalf, math), theta);
    return {endpoint_series_jet(square, EndpointSeries::CosHalf, math), vector[0], vector[1],
            vector[2]};
}

Vector inverse_right(const Vector& theta, const Vector& u, const JetMath& math) {
    const auto argument = math.scale(math.squared_norm(theta), 1, 20);
    const auto coefficient = math.divide(series(argument, Series::correction, math),
                                         math.scale(series(argument, Series::sinc, math), 4));
    const auto cross = math.cross(theta, u);
    return math.plus(math.plus(u, math.act(math.c(1, 2), cross)),
                     math.act(coefficient, math.cross(theta, cross)));
}

Vector right_action(const Vector& theta, const Vector& u, const JetMath& math) {
    const auto x = math.squared_norm(theta);
    const auto c = endpoint_series_jet(x, EndpointSeries::RightJacobianCross, math);
    const auto s = endpoint_series_jet(x, EndpointSeries::RightJacobianSquare, math);
    const auto first = math.cross(theta, u);
    return math.plus(math.plus(u, math.act(math.neg(c), first)),
                     math.act(s, math.cross(theta, first)));
}

struct Buffer {
    std::span<Interval> coefficients;
    Endpoint tail{};
    [[nodiscard]] Polynomial view() const noexcept {
        return {coefficients, tail};
    }
};
struct Pool {
    std::span<Interval> storage;
    std::size_t used{}, maximum{};
    Buffer take(std::size_t count) {
        if (count > storage.size() - used)
            throw ArithmeticStop{FailureCode::ResourceExceeded};
        auto result = storage.subspan(used, count);
        used += count;
        maximum = std::max(maximum, used);
        std::ranges::fill(result, Interval{});
        return {result, {}};
    }
};
struct Rewind {
    Pool& pool;
    const std::size_t mark = pool.used;
    ~Rewind() {
        pool.used = mark;
    }
};

using B6 = std::array<Buffer, 6>;
using B12 = std::array<B6, 2>;

struct Polynomials {
    const JetMath& math;
    Scratch scratch;
    Pool pool;
    Interval material_length;

    B6 vector(std::size_t count) {
        B6 result;
        for (auto& b : result)
            b = pool.take(count);
        return result;
    }
    B12 two(std::size_t count) {
        return {vector(count), vector(count)};
    }

    void add_times(Buffer& out, const Polynomial& a, const Interval& multiplier) const {
        if (zero(multiplier))
            return;
        if (a.coefficients.size() > out.coefficients.size())
            throw ArithmeticStop{FailureCode::InvalidInput};
        for (std::size_t k = 0; k < a.coefficients.size(); ++k)
            out.coefficients[k] =
                math.s.add(out.coefficients[k], math.s.product(a.coefficients[k], multiplier));
        const auto scale = std::max(magnitude(multiplier.low), magnitude(multiplier.high));
        const auto bias = ceil_div(Wide{a.tail} * scale, Math::grid());
        const Wide accumulated = Wide{out.tail} + bias;
        if (accumulated > max_unsigned(endpoint_bits))
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        out.tail = Endpoint{accumulated};
    }

    void convolve(Buffer& out, const Polynomial& a, const Polynomial& b, const Interval& scale) {
        const auto product = multiply_polynomials(a, b, scratch, math.s.work);
        add_times(out, product, scale);
    }

    [[nodiscard]] Interval integrated(const Polynomial& p) const {
        Wide lo{}, hi{};
        for (std::size_t i = 0; i < p.coefficients.size(); ++i) {
            math.s.work.charge();
            lo += floor_div(Wide{p.coefficients[i].low}, Wide{i + 1});
            hi += ceil_div(Wide{p.coefficients[i].high}, Wide{i + 1});
        }
        lo -= Wide{p.tail};
        hi += Wide{p.tail};
        const auto cap = max_unsigned(endpoint_bits);
        if (lo < -cap || hi > cap)
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        return math.s.product({Endpoint{lo}, Endpoint{hi}}, material_length);
    }
};

struct PosePolynomial {
    std::array<std::array<Buffer, grades>, 12> cell;
    [[nodiscard]] Polynomial at(unsigned row, unsigned column, unsigned mask) const {
        return cell[row * 4 + column][mask].view();
    }
};

Wide weighted_norm_upper(const Mat& a, int shift) {
    Wide maximum = 0;
    for (const auto& row : a) {
        Wide sum = 0;
        for (const auto& item : row)
            for (unsigned mask = 0; mask < grades; ++mask)
                sum += std::max(magnitude(item[mask].low), magnitude(item[mask].high)) *
                       (Wide{1} << (shift * (3 - std::popcount(mask))));
        maximum = std::max(maximum, sum);
    }
    return ceil_div(maximum, Math::grid() << (3 * shift));
}

PosePolynomial pose(const LogPose& log, Polynomials& ops) {
    const auto& m = ops.math;
    PosePolynomial value;
    const auto normalized = m.s.quotient(m.s.scalar(1), ops.material_length);
    Mat generator{}, power_coeff = m.identity<4>();
    const Rot H = m.skew(log.omega);
    for (unsigned i = 0; i < 3; ++i) {
        for (unsigned j = 0; j < 3; ++j) {
            generator[i][j] = H[i][j];
            power_coeff[i][j] = log.first_frame[i][j];
        }
        generator[i][3] = m.times(log.translation[i], normalized);
        power_coeff[i][3] = m.times(log.first_position[i], normalized);
    }
    // Each jet grade is weighted by rho^grade. A smaller dyadic rho
    // bounds large time derivatives without changing the physical data.
    // Undo that same weight on each tail. Through grade three the largest
    // shift is 36 bits, within the checked 768-bit intermediates even for
    // 384-bit input endpoints and the grid conversion of exp_tail below.
    int shift = 4;
    while (weighted_norm_upper(generator, shift) > 6) {
        if (shift == 12)
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        ++shift;
        m.s.work.charge();
    }

    // Bound G1 exp(x G) on [0,1] in the weighted row norm (rho = 2^-shift).
    // The first position and its virtual translation both scale as 1/L.
    // Only G determines the series ratio. G1 multiplies the entire remainder.
    const Wide exp_tail = weighted_norm_upper(power_coeff, shift) * power(6, 65) * 66;
    const Wide exp_den = factorial(65) * 60;
    for (unsigned a = 0; a < value.cell.size(); ++a) {
        for (unsigned mask = 0; mask < grades; ++mask) {
            auto& cell = value.cell[a][mask];
            cell = ops.pool.take(pose_columns);
            const Wide factor = Wide{1} << (shift * std::popcount(mask));
            const auto tail = m.s.scalar(exp_tail * factor, exp_den);
            cell.tail = a % 4 == 3 ? m.s.product(tail, ops.material_length).high : tail.high;
        }
    }

    const auto& restored = ops.material_length;
    for (std::size_t k = 0; k < pose_columns; ++k) {
        for (unsigned i = 0; i < 3; ++i) {
            for (unsigned j = 0; j < 4; ++j) {
                const auto coeff =
                    j == 3 ? m.times(power_coeff[i][j], restored) : power_coeff[i][j];
                for (unsigned mask = 0; mask < grades; ++mask)
                    value.cell[i * 4 + j][mask].coefficients[k] = coeff[mask];
            }
        }
        if (k + 1 == pose_columns)
            break;
        const auto reciprocal = m.s.scalar(1, k + 1);
        power_coeff = m.product(power_coeff, generator);
        for (auto& row : power_coeff)
            for (auto& item : row)
                item = m.times(item, reciprocal);
    }
    return value;
}

void body(B6& out, const PosePolynomial& p, unsigned diff_mask, unsigned retained,
          Polynomials& ops) {
    const auto unity = ops.math.s.scalar(1);
    const auto half = ops.math.s.scalar(1, 2), minus_half = ops.math.s.negate(half);
    for (unsigned left = 0; left < grades; ++left) {
        if ((left & retained) != left)
            continue;
        const unsigned r = (retained ^ left) | diff_mask;
        for (unsigned i = 0; i < 3; ++i) {
            const auto a = (i + 1) % 3, b = (i + 2) % 3;
            for (unsigned k = 0; k < 3; ++k) {
                ops.convolve(out[i], p.at(k, i, left), p.at(k, 3, r), unity);
                ops.convolve(out[i + 3], p.at(k, b, left), p.at(k, a, r), half);
                ops.convolve(out[i + 3], p.at(k, a, left), p.at(k, b, r), minus_half);
            }
        }
    }
}

using Section = Matrix<Interval, 6, 6>;
void apply_mass(B6& out, const Section& m, const B6& a, Polynomials& ops) {
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j < 6; ++j)
            ops.add_times(out[i], a[j].view(), m[i][j]);
}

void add_cross(B6& out, unsigned offset, const B6& a, unsigned a0, const B6& b, unsigned b0,
               Polynomials& ops) {
    const auto plus = ops.math.s.scalar(1), minus = ops.math.s.negate(plus);
    for (unsigned i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        ops.convolve(out[i + offset], a[j + a0].view(), b[k + b0].view(), plus);
        ops.convolve(out[i + offset], a[k + a0].view(), b[j + b0].view(), minus);
    }
}
void add_momentum_transport(B6& out, const B6& a, const B6& b, Polynomials& ops) {
    add_cross(out, 0, a, 3, b, 0, ops);
    add_cross(out, 3, a, 0, b, 0, ops);
    add_cross(out, 3, a, 3, b, 3, ops);
}

struct FiniteStage {
    std::array<Quat, 2> anchor, orientation;
    std::array<Vector, 2> theta, r, body_w, body_alpha, world_v, world_a;
};

LogPose beam_motion(const FiniteStage& step, const JetMath& m) {
    std::array<Quat, 2> q;
    auto position = step.r;
    for (unsigned node = 0; node < 2; ++node) {
        Vector tiny{};
        for (unsigned k = 0; k < 3; ++k) {
            for (const auto d : {0U, direction}) {
                tiny[k][time_a | d] = tiny[k][time_b | d] = step.body_w[node][k][d];
                tiny[k][time_a | time_b | d] = step.body_alpha[node][k][d];
                position[node][k][time_a | d] = position[node][k][time_b | d] =
                    step.world_v[node][k][d];
                position[node][k][time_a | time_b | d] = step.world_a[node][k][d];
            }
        }
        q[node] = product(step.orientation[node], increment(tiny, m), m);
    }
    return from_endpoints(q[0], q[1], position[0], position[1], m);
}

LogPose virtual_column(const FiniteStage& step, unsigned column, const JetMath& m) {
    auto theta = step.theta, position = step.r;
    const auto node = column / 6, axis = column % 6;
    if (axis < 3)
        position[node][axis][time_a] = m.s.scalar(1);
    else
        theta[node][axis - 3][time_a] = m.s.scalar(1);
    const auto a = product(step.anchor[0], finite_rotation(theta[0], m), m);
    const auto b = product(step.anchor[1], finite_rotation(theta[1], m), m);
    return from_endpoints(a, b, position[0], position[1], m);
}

void add_work(Buffer& value, const B6& a, const B6& b, Polynomials& ops) {
    const auto unity = ops.math.s.scalar(1);
    for (unsigned j = 0; j < 6; ++j)
        ops.convolve(value, a[j].view(), b[j].view(), unity);
}

using SectionVector = std::array<Interval, 6>;
using LoadVector = std::array<Interval, 3>;
namespace pchip = aero::detail::pchip;

struct PointLoad {
    Interval coordinate;
    LoadVector value;
    bool couple{}, body{};
};

struct Particle {
    Interval coordinate, mass;
};

struct TipBody {
    Interval mass;
    LoadVector lever;
    Matrix<Interval, 3, 3> inertia;
};

// End-frame velocity v and angular velocity w produce centre velocity
// R^T v + w x c in the body frame. Use its material acceleration, including
// transport, for the gravity-corrected force. The couple is about the tip.
std::array<Jet, 6> tip_action(const TipBody& body, const Rot& frame, const Vector& theta,
                              const Vector& acceleration, const Vector& spin, const Vector& alpha,
                              const JetMath& m) {
    Vector c{};
    Rot inertia{};
    for (std::size_t i = 0; i < 3; ++i) {
        c[i] = constant(body.lever[i]);
        for (std::size_t j = 0; j < 3; ++j)
            inertia[i][j] = constant(body.inertia[i][j]);
    }
    const auto offset = m.plus(m.cross(alpha, c), m.cross(spin, m.cross(spin, c)));
    const auto force =
        m.act(constant(body.mass), m.plus(m.value(transpose(frame), acceleration), offset));
    const auto torque = m.plus(
        m.cross(c, force), m.plus(m.value(inertia, alpha), m.cross(spin, m.value(inertia, spin))));
    const auto world = m.value(frame, force);
    // J_r(theta)^T = J_r(-theta). Differentiate the pullback too.
    const auto chart = right_action(m.act(m.c(-1), theta), torque, m);
    return {world[0], world[1], world[2], chart[0], chart[1], chart[2]};
}

struct PrescribedLoads {
    std::optional<TipBody> tip;
    core::PlannedBuffer<Particle> particles;
    std::size_t particle_count{};
    [[nodiscard]] std::span<const Particle> attached() const noexcept {
        return particles.values().first(particle_count);
    }
    core::PlannedBuffer<PointLoad> points;
    std::size_t point_count{};
    LoadVector gravity{}, centre{};
};

Interval at_point(const Polynomial& polynomial, const Interval& coordinate, const Math& m) {
    Interval result{};
    for (const auto& coefficient : polynomial.coefficients | std::views::reverse)
        result = m.add(coefficient, m.product(coordinate, result));
    return m.widen(result, Wide{polynomial.tail});
}

Jet point_work(const PosePolynomial& pose, const PointLoad& load, const JetMath& m) {
    Vector translation{}, load_value{};
    Rot R{};
    constexpr std::array masks{0U, time_a, direction, time_a | direction};
    for (unsigned i = 0; i < 3; ++i) {
        load_value[i] = constant(load.value[i]);
        for (const auto mask : masks) {
            if (!load.couple && (mask & time_a) != 0)
                translation[i][mask] = at_point(pose.at(i, 3, mask), load.coordinate, m.s);
            if (load.couple || load.body)
                for (unsigned j = 0; j < 3; ++j)
                    R[i][j][mask] = at_point(pose.at(i, j, mask), load.coordinate, m.s);
        }
    }
    if (load.body)
        load_value = m.value(R, load_value);
    if (load.couple) {
        // Differentiate the spatial axial vector, including its moving frame.
        Rot virtual_rotation{};
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j) {
                virtual_rotation[i][j][time_a] = R[i][j][time_a];
                virtual_rotation[i][j][time_a | direction] = R[i][j][time_a | direction];
                R[i][j][time_a] = R[i][j][time_a | direction] = {};
            }
        const auto skew = m.product(virtual_rotation, transpose(R));
        for (unsigned i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            translation[i] = m.scale(m.add(skew[k][j], m.neg(skew[j][k])), 1, 2);
        }
    }
    return m.dot(load_value, translation);
}

Interval gravity_work(const PosePolynomial& pose, const PrescribedLoads& loads,
                      const Interval& line_density, unsigned mask, const Polynomials& ops) {
    const auto& m = ops.math.s;
    Interval result{};
    for (unsigned i = 0; i < 3; ++i) {
        if (zero(loads.gravity[i]))
            continue;
        auto centre = ops.integrated(pose.at(i, 3, mask));
        for (unsigned j = 0; j < 3; ++j)
            if (!zero(loads.centre[j]))
                centre =
                    m.add(centre, m.product(loads.centre[j], ops.integrated(pose.at(i, j, mask))));
        result = m.add(result, m.product(loads.gravity[i], centre));
    }
    return m.product(line_density, result);
}

struct ConstitutiveLaw {
    Section stiffness{}, viscosity{};
    SectionVector relaxed_strain{};
    Interval residual_energy{};
};

struct ElementAction {
    std::array<Interval, 12> force{}, derivative{};
    Interval stored_energy{}, dissipated_power{};
};

SectionVector relative_strain_component(const LogPose& log, unsigned coefficient) {
    SectionVector result;
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = log.translation[i][coefficient];
        result[i + 3] = log.omega[i][coefficient];
    }
    return result;
}

Interval section_product(const SectionVector& a, const SectionVector& b, const Math& m) {
    Interval result{};
    for (std::size_t i = 0; i < a.size(); ++i)
        result = m.add(result, m.product(a[i], b[i]));
    return result;
}

SectionVector section_product(const Section& matrix, const SectionVector& strain, const Math& m) {
    SectionVector result;
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] = section_product(matrix[i], strain, m);
    return result;
}

struct SectionResponse {
    SectionVector wrench{}, directional_wrench{}, elastic{}, viscous{};
    Interval energy{}, power{};
};

SectionResponse section_response(const ConstitutiveLaw& law, const LogPose& motion,
                                 const Interval& length, const Math& m) {
    auto strain = relative_strain_component(motion, 0);
    auto strain_direction = relative_strain_component(motion, direction);
    auto strain_rate = relative_strain_component(motion, time_a);
    auto rate_direction = relative_strain_component(motion, time_a | direction);
    for (std::size_t i = 0; i < strain.size(); ++i) {
        strain[i] = m.subtract(m.quotient(strain[i], length), law.relaxed_strain[i]);
        strain_direction[i] = m.quotient(strain_direction[i], length);
        strain_rate[i] = m.quotient(strain_rate[i], length);
        rate_direction[i] = m.quotient(rate_direction[i], length);
    }

    SectionResponse response;
    auto& elastic = response.elastic;
    auto& viscous = response.viscous;
    elastic = section_product(law.stiffness, strain, m);
    viscous = section_product(law.viscosity, strain_rate, m);
    const auto delta_elastic = section_product(law.stiffness, strain_direction, m);
    const auto delta_viscous = section_product(law.viscosity, rate_direction, m);
    for (std::size_t i = 0; i < strain.size(); ++i) {
        response.wrench[i] = m.add(elastic[i], viscous[i]);
        response.directional_wrench[i] = m.add(delta_elastic[i], delta_viscous[i]);
    }
    response.energy =
        m.product(length, m.add(m.product(m.scalar(1, 2), section_product(strain, elastic, m)),
                                law.residual_energy));
    response.power = m.product(length, section_product(strain_rate, viscous, m));
    return response;
}

struct ConstitutiveRow {
    Interval force, tangent;
};

ConstitutiveRow constitutive_row(const LogPose& virtual_pose, const SectionResponse& response,
                                 const Math& math, bool differentiate) {
    // The factor 1/L in B(q) cancels the integration measure.
    const auto virtual_twist = relative_strain_component(virtual_pose, time_a);
    ConstitutiveRow row{section_product(virtual_twist, response.wrench, math), {}};
    if (differentiate) {
        const auto virtual_direction = relative_strain_component(virtual_pose, time_a | direction);
        row.tangent = math.add(section_product(virtual_twist, response.directional_wrench, math),
                               section_product(virtual_direction, response.wrench, math));
    }
    return row;
}

enum class ElementDirection : std::uint8_t { Trial, Acceleration };

ElementAction solve(const FiniteStage& step, const Section& mass, Polynomials& ops,
                    const ConstitutiveLaw* constitutive, const PrescribedLoads* loads,
                    ElementDirection differentiated) {
    const auto& m = ops.math;
    const bool trial_direction = differentiated == ElementDirection::Trial;
    auto force = ops.two(wrench_columns);
    const auto particles = loads ? loads->attached() : std::span<const Particle>{};
    B6 acceleration{};
    if (!particles.empty())
        acceleration = ops.vector(pose_columns);
    std::optional<SectionResponse> material_response;
    {
        const Rewind lifetime{ops.pool};
        const auto material = beam_motion(step, m);
        if (constitutive != nullptr)
            material_response.emplace(
                section_response(*constitutive, material, ops.material_length, m.s));
        const auto poly = pose(material, ops);
        if (!particles.empty())
            for (unsigned i = 0; i < 6; ++i) {
                const auto a = poly.at(i % 3, 3, time_a | time_b | (i < 3 ? 0U : direction));
                std::ranges::copy(a.coefficients, acceleration[i].coefficients.begin());
                acceleration[i].tail = a.tail;
            }
        auto speed = ops.two(twist_columns), rate = ops.two(twist_columns);
        auto momentum = ops.two(twist_columns);
        for (unsigned k = 0; k < 2; ++k) {
            const auto mask = k == 0 ? 0U : direction;
            if (k == 0 || trial_direction) {
                body(speed[k], poly, time_a, mask, ops);
                apply_mass(momentum[k], mass, speed[k], ops);
            }
            body(rate[k], poly, time_a, time_b | mask, ops);
            apply_mass(force[k], mass, rate[k], ops);
        }
        add_momentum_transport(force[0], speed[0], momentum[0], ops);
        if (trial_direction) {
            add_momentum_transport(force[1], speed[0], momentum[1], ops);
            add_momentum_transport(force[1], speed[1], momentum[0], ops);
        }
    }
    ElementAction answer;
    if (material_response) {
        answer.stored_energy = material_response->energy;
        answer.dissipated_power = material_response->power;
    }
    for (unsigned row = 0; row < answer.derivative.size(); ++row) {
        const Rewind lifetime{ops.pool};
        const auto virtual_pose = virtual_column(step, row, m);
        const auto poly = pose(virtual_pose, ops);
        auto column = ops.two(twist_columns);
        body(column[0], poly, time_a, 0, ops);
        if (trial_direction)
            body(column[1], poly, time_a, direction, ops);
        {
            const Rewind temporary{ops.pool};
            auto derivative = ops.pool.take(virtual_work_columns);
            add_work(derivative, column[0], force[1], ops);
            if (trial_direction)
                add_work(derivative, column[1], force[0], ops);
            answer.derivative[row] = ops.integrated(derivative.view());
        }
        Interval particle_force{};
        // Work of centreline point inertia in world coordinates. A physical
        // acceleration direction holds the configuration (and hence J) fixed.
        if (loads)
            for (const auto& point : particles)
                for (unsigned i = 0; i < 3; ++i) {
                    const auto at = [&](const Polynomial& p) {
                        return at_point(p, point.coordinate, m.s);
                    };
                    const auto J = at(poly.at(i, 3, time_a));
                    const auto da = at(acceleration[i + 3].view());
                    auto variation = m.s.product(J, da);
                    const auto a = at(acceleration[i].view());
                    const auto relative =
                        material_response ? m.s.subtract(a, loads->gravity[i]) : a;
                    if (material_response)
                        particle_force = m.s.add(particle_force,
                                                 m.s.product(point.mass, m.s.product(J, relative)));
                    if (trial_direction)
                        variation =
                            m.s.add(variation,
                                    m.s.product(at(poly.at(i, 3, time_a | direction)), relative));
                    answer.derivative[row] =
                        m.s.add(answer.derivative[row], m.s.product(point.mass, variation));
                }
        if (material_response) {
            auto residual = ops.pool.take(virtual_work_columns);
            add_work(residual, column[0], force[0], ops);
            const auto material =
                constitutive_row(virtual_pose, *material_response, m.s, trial_direction);
            answer.force[row] = m.s.add(ops.integrated(residual.view()), material.force);
            if (trial_direction)
                answer.derivative[row] = m.s.add(answer.derivative[row], material.tangent);
            if (loads != nullptr) {
                auto value = gravity_work(poly, *loads, mass[0][0], time_a, ops);
                Interval derivative{};
                if (trial_direction)
                    derivative = gravity_work(poly, *loads, mass[0][0], time_a | direction, ops);
                for (const auto& load : loads->points.values().first(loads->point_count)) {
                    const auto work = point_work(poly, load, m);
                    value = m.s.add(value, work[time_a]);
                    if (trial_direction)
                        derivative = m.s.add(derivative, work[time_a | direction]);
                }
                answer.force[row] = m.s.add(m.s.subtract(answer.force[row], value), particle_force);
                if (trial_direction)
                    answer.derivative[row] = m.s.subtract(answer.derivative[row], derivative);
            }
        }
    }
    if (loads && loads->tip) {
        auto acceleration_world = step.world_a[1];
        if (material_response)
            for (std::size_t i = 0; i < 3; ++i)
                acceleration_world[i][0] =
                    m.s.subtract(acceleration_world[i][0], loads->gravity[i]);
        const auto tip = tip_action(*loads->tip, rotation(step.orientation[1], m), step.theta[1],
                                    acceleration_world, step.body_w[1], step.body_alpha[1], m);
        for (std::size_t i = 0; i < 6; ++i) {
            if (material_response)
                answer.force[6 + i] = m.s.add(answer.force[6 + i], tip[i][0]);
            answer.derivative[6 + i] = m.s.add(answer.derivative[6 + i], tip[i][direction]);
        }
    }
    return answer;
}

constexpr std::size_t original_beam_columns = 12;

std::array<Interval, original_beam_columns * original_beam_columns>
assemble_mass_columns(const FiniteStage& step, const Section& mass, Polynomials& ops,
                      core::ResourcePlan& plan, const PrescribedLoads* loads = nullptr) {
    const auto particles = loads ? loads->attached() : std::span<const Particle>{};
    auto storage =
        take(plan.allocate<Interval>(original_beam_columns * 6 * twist_columns, operation));
    std::array<B6, original_beam_columns> columns;
    const auto& m = ops.math;
    for (std::size_t j = 0; j < columns.size(); ++j) {
        const Rewind lifetime{ops.pool};
        const auto poly = pose(virtual_column(step, static_cast<unsigned>(j), m), ops);
        for (std::size_t k = 0; k < 6; ++k) {
            auto coefficients =
                storage.values().subspan((6 * j + k) * twist_columns, twist_columns);
            columns[j][k] = Buffer{coefficients, {}};
        }
        body(columns[j], poly, time_a, 0, ops);
    }
    std::array<Interval, original_beam_columns * original_beam_columns> result;
    for (std::size_t j = 0; j < columns.size(); ++j) {
        const Rewind lifetime{ops.pool};
        auto momentum = ops.vector(twist_columns);
        apply_mass(momentum, mass, columns[j], ops);
        for (std::size_t i = 0; i < columns.size(); ++i) {
            const Rewind temporary{ops.pool};
            auto work = ops.pool.take(virtual_work_columns);
            add_work(work, columns[i], momentum, ops);
            result[i * original_beam_columns + j] = ops.integrated(work.view());
        }
    }
    // The first three body-twist entries are R^T J. Orthogonality
    // removes R in the translational point mass product.
    for (const auto& point : particles) {
        std::array<LoadVector, original_beam_columns> J{};
        for (std::size_t i = 0; i < columns.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                J[i][k] = at_point(columns[i][k].view(), point.coordinate, m.s);
        for (std::size_t i = 0; i < columns.size(); ++i)
            for (std::size_t j = 0; j < columns.size(); ++j) {
                Interval dot{};
                for (std::size_t k = 0; k < 3; ++k)
                    dot = m.s.add(dot, m.s.product(J[i][k], J[j][k]));
                auto& entry = result[i * original_beam_columns + j];
                entry = m.s.add(entry, m.s.product(point.mass, dot));
            }
    }
    if (loads && loads->tip) {
        const auto frame = rotation(step.orientation[1], m);
        // At a fixed pose the mass column has zero velocity, no gravity
        // and a unit chart acceleration. No angular curvature bias remains.
        for (std::size_t j = 0; j < 6; ++j) {
            Vector world{}, angular{};
            (j < 3 ? world : angular)[j % 3] = m.c(1);
            const auto column = tip_action(*loads->tip, frame, step.theta[1], world, {},
                                           right_action(step.theta[1], angular, m), m);
            for (std::size_t i = 0; i < 6; ++i) {
                auto& entry = result[(i + 6) * original_beam_columns + j + 6];
                entry = m.s.add(entry, column[i][0]);
            }
        }
    }
    // Both contractions enclose the same bilinear form because the prepared
    // section mass is symmetric. Intersect their independent roundoff bounds.
    for (std::size_t i = 0; i < columns.size(); ++i)
        for (std::size_t j = 0; j < i; ++j) {
            m.s.work.charge();
            auto& a = result[i * original_beam_columns + j];
            auto& b = result[j * original_beam_columns + i];
            const Interval agreement{std::max(a.low, b.low), std::min(a.high, b.high)};
            if (agreement.low > agreement.high)
                throw ArithmeticStop{FailureCode::PrecisionUnresolved};
            a = b = agreement;
        }
    return result;
}

Interval from_case(const uvlas::structure::ExactRational& x, const Math& math) {
    if (x.numerator_bits() > intermediate_bits - fraction_bits ||
        x.denominator_bits() > intermediate_bits)
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    const auto words = sd::rank_fraction<Wide>(x);
    return math.scalar(words.numerator, words.denominator);
}

Interval from_case(const sd::BeamLogInterval& x, const Math& math) {
    return {from_case(x.lower, math).low, from_case(x.upper, math).high};
}

namespace schema = io::schema;
constexpr io::SchemaDimension seconds{{0, 0, 1, 0}}, metres{{1, 0, 0, 0}};
constexpr io::SchemaDimension force_units{{1, 1, -2, 0}}, couple_units{{2, 1, -2, 0}};
constexpr io::SchemaDimension gravity_units{{1, 0, -2, 0}};

template <class Field>
structure::ExactRational load_number(const io::SiCase& source, Field field,
                                     io::SchemaDimension expected, sd::ReferenceArithmetic& a) {
    a.charge();
    const auto recipe = take(source.quantity(field)).recipe;
    if (recipe.dimensions.exponents != expected.exponents || recipe.pi_power != 0)
        throw ArithmeticStop{FailureCode::InvalidInput};
    return take(io::materialize_rational(recipe, a.leaf_limits, a.plan));
}

template <class Field>
LoadVector load_vector(const io::SiCase& source, Field field, io::SchemaDimension expected,
                       sd::ReferenceArithmetic& a, const Math& m) {
    LoadVector result;
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] =
            from_case(load_number(source, take(field.at(sd::partition_index(i))), expected, a), m);
    return result;
}

pchip::RationalView load_view(const io::detail::SiRationalWords& words) {
    const auto view = words.view();
    return {view.sign, view.numerator, view.denominator};
}

Interval from_case(pchip::RationalView value, const Math& m) {
    const auto integer = [](std::span<const std::uint32_t> words, std::size_t cap) {
        if (words.size() > (cap + 31) / 32 ||
            (!words.empty() &&
             32 * (words.size() - 1) + static_cast<std::size_t>(std::bit_width(words.back())) >
                 cap))
            throw ArithmeticStop{FailureCode::PrecisionUnresolved};
        Wide result{};
        for (const auto word : words | std::views::reverse)
            result = (result << 32) + word;
        return result;
    };
    auto numerator = integer(value.numerator, intermediate_bits - fraction_bits);
    const auto denominator = integer(value.denominator, intermediate_bits);
    if (value.sign < 0)
        numerator = -numerator;
    return m.scalar(numerator, denominator);
}

LoadVector pchip_load_series(const io::SiCase& source, const schema::TimeSeriesPchip& table,
                             io::SchemaDimension dimension, const CaseReferenceClockSample& time,
                             const case_clock_detail::Grid::Interval& interval,
                             const CaseUniformFlowLimits& limits, pchip::CurveLimits& remaining,
                             sd::ReferenceArithmetic& a, const Math& m) {
    const auto count = table.times.size();
    if (count < 2 || table.values.size() != count)
        throw ArithmeticStop{FailureCode::InvalidInput};
    const auto outside = table.outside.record();
    const auto* periodic = std::get_if<schema::OutsidePeriodic>(&outside);
    const auto extra = periodic ? 1U : 0U;
    if (extra > limits.maximum_exact_numbers || count > (limits.maximum_exact_numbers - extra) / 4)
        throw ArithmeticStop{FailureCode::ResourceExceeded};
    const auto size = sd::partition_index(4 * count + extra);
    auto words = take(a.plan.allocate<io::detail::SiRationalWords>(size, operation));
    auto views = take(a.plan.allocate<pchip::RationalView>(size, operation));
    const auto import = [&](const auto& field, io::SchemaDimension expected) {
        const auto exact = load_number(source, field, expected, a);
        return take(io::detail::copy_rational_words(exact, a.plan, a.limits.cancellation));
    };
    const auto store = [&](std::size_t i, io::detail::SiRationalWords owned) {
        words.values()[i] = std::move(owned);
        views.values()[i] = load_view(words.values()[i]);
    };
    for (std::size_t i = 0; i < count; ++i) {
        store(i, import(take(table.times.at(sd::partition_index(i))), seconds));
        const auto row = take(table.values.at(sd::partition_index(i)));
        for (std::size_t j = 0; j < 3; ++j)
            store(count + 3 * i + j, import(take(row.at(sd::partition_index(j))), dimension));
    }
    using Words = io::detail::SiRationalWords;
    const auto encode = [&](const structure::ExactRational& exact) -> Words {
        return take(io::detail::copy_rational_words(exact, a.plan, a.limits.cancellation));
    };
    auto begin = encode(interval.begin);
    auto end = encode(interval.end);
    decltype(pchip::BoundaryRequest::policy) policy = pchip::RejectBoundary{};
    if (periodic != nullptr) {
        store(4 * count, import(periodic->period, seconds));
        policy = pchip::PeriodicBoundary{views.values().back()};
    } else {
        const auto edge = std::get<schema::OutsideRejectHold>(outside).kind.selected();
        if (edge == decltype(edge)::ItemHold) {
            // Prescribed loads request values only. A hold can have a slope
            // jump at a clock event, so qualify C1 on the interior curve.
            const auto first = load_number(source, take(table.times.at(0)), seconds, a);
            const auto last = load_number(
                source, take(table.times.at(sd::partition_index(count - 1))), seconds, a);
            const auto middle = a.div(a.add(first, last), a.constant("2"));
            begin = encode(middle);
            end = encode(middle);
            policy = pchip::HoldBoundary{};
        }
    }
    const pchip::BoundaryRequest boundary{load_view(begin), load_view(end), policy};
    // The three caller-provided load dimensions have small fixed exponents.
    const numerics::SiDimension units{{static_cast<std::int8_t>(dimension.exponents[0]),
                                       static_cast<std::int8_t>(dimension.exponents[1]),
                                       static_cast<std::int8_t>(dimension.exponents[2]), 0, 0, 0,
                                       0}};
    const std::array dimensions{units, units, units};
    const pchip::PreparationRequest request{
        {views.values().first(count), views.values().subspan(count, 3 * count), 3},
        dimensions,
        boundary,
        {},
        time.address.stamp};
    pchip::CurveWorkspace workspace;
    const auto reserve = [&](const auto& admission) {
        // The forecast also performs work. Budget both it and the execution.
        if (admission.reserved_steps > remaining.arithmetic.steps / 2)
            throw ArithmeticStop{FailureCode::ResourceExceeded};
        auto execution = remaining;
        execution.arithmetic.steps -= admission.reserved_steps;
        remaining.arithmetic.steps -= 2 * admission.reserved_steps;
        const auto allowance = remaining.metadata.selection();
        if (const auto* estimate = std::get_if<numerics::linear::EstimateAdmission>(&allowance)) {
            if (admission.metadata_estimate_bytes > estimate->bytes)
                throw ArithmeticStop{FailureCode::ResourceExceeded};
            remaining.metadata = numerics::linear::EstimateAdmission{
                estimate->bytes - admission.metadata_estimate_bytes};
        }
        return execution;
    };
    const auto prepared = take(pchip::prepare_pchip_curve(
        request, workspace,
        reserve(take(pchip::forecast_pchip_prepare(request, remaining, a.limits.cancellation))),
        a.plan, a.limits.cancellation));
    const auto retained = take(prepared.retain_input());
    const auto time_words =
        take(io::detail::copy_rational_words(time.seconds, a.plan, a.limits.cancellation));
    const pchip::PchipQuery query{load_view(time_words), pchip::JetOrder::Value, time.address.side};
    const auto evaluated = take(pchip::evaluate_pchip_curve(
        prepared, retained, query, workspace,
        reserve(take(pchip::forecast_pchip_evaluation(prepared, retained, query, remaining,
                                                      a.limits.cancellation))),
        a.plan, a.limits.cancellation));
    LoadVector result;
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] = from_case(take(evaluated.derivative(i, pchip::JetOrder::Value)), m);
    return result;
}

template <class Field>
LoadVector load_series(const io::SiCase& source, Field field, io::SchemaDimension expected,
                       const CaseReferenceClockSample& time,
                       const case_clock_detail::Grid::Interval& interval,
                       const CaseUniformFlowLimits& limits, pchip::CurveLimits& remaining,
                       sd::ReferenceArithmetic& a, const Math& m) {
    const auto series = field.record();
    if (const auto* fixed = std::get_if<schema::TimeSeriesConstant>(&series))
        return load_vector(source, fixed->value, expected, a, m);
    if (const auto* table = std::get_if<schema::TimeSeriesPchip>(&series))
        return pchip_load_series(source, *table, expected, time, interval, limits, remaining, a, m);
    const auto* poly = std::get_if<schema::TimeSeriesPolynomial>(&series);
    if (poly == nullptr)
        throw ArithmeticStop{FailureCode::Unsupported};
    const auto first = load_number(source, take(poly->domain.at(0)), seconds, a);
    const auto last = load_number(source, take(poly->domain.at(1)), seconds, a);
    const auto origin = load_number(source, poly->origin, seconds, a);
    const auto scale = load_number(source, poly->scale, seconds, a);
    if (scale.sign() <= 0 || a.compare(first, last) >= 0 || a.compare(time.seconds, first) < 0 ||
        a.compare(time.seconds, last) > 0)
        throw ArithmeticStop{FailureCode::InvalidInput};
    const auto u = from_case(a.div(a.sub(time.seconds, origin), scale), m);
    LoadVector result{};
    for (auto k = poly->coefficients.size(); k > 0; --k) {
        const auto coeff = load_vector(
            source, take(poly->coefficients.at(sd::partition_index(k - 1))), expected, a, m);
        for (std::size_t j = 0; j < result.size(); ++j)
            result[j] = m.add(coeff[j], m.product(u, result[j]));
    }
    return result;
}

PointLoad qualify_point_load(const io::SiCase& source, const CaseBeamReferenceData& ref,
                             const schema::MaterialPoint& point, const LoadVector& value,
                             bool couple, bool body, sd::ReferenceArithmetic& a, const Math& m) {
    if (!case_beam_matches_target(point.target.record(), ref.beam))
        throw ArithmeticStop{FailureCode::InvalidInput};
    if (point.side.selected() != decltype(point.side.selected())::ItemInterior)
        throw ArithmeticStop{FailureCode::Unsupported};
    const auto coordinate = load_number(source, take(point.coordinates.at(0)), metres, a);
    if (coordinate.sign() < 0 || a.compare(coordinate, ref.material_length_metres) > 0 ||
        take(point.coordinates.at(1)).number().sign != 0 ||
        take(point.coordinates.at(2)).number().sign != 0)
        throw ArithmeticStop{FailureCode::InvalidInput};
    const auto u = from_case(a.div(coordinate, ref.material_length_metres), m);
    return {u, value, couple, body};
}

PrescribedLoads qualify_loads(const io::SiCase& source, const CaseBeamReferenceData& ref,
                              const CaseReferenceClockSample& time,
                              const case_clock_detail::Grid::Interval& interval,
                              const CaseUniformFlowLimits& limits, sd::ReferenceArithmetic& a,
                              const Math& m) {
    const auto& config = take(source.source_case()).get();
    if (!io::detail::same_identity(take(config.identity()), ref.case_source))
        throw ArithmeticStop{FailureCode::StaleGeneration};
    const auto root = take(config.root());
    const auto model = root.model.record();
    const auto beams = model.beams;
    for (std::size_t i = 0; i < beams.size(); ++i) {
        a.visit(1);
        const auto beam = take(beams.at(sd::partition_index(i))).record();
        if (beam.id.unsigned_value() != ref.beam)
            continue;
        PrescribedLoads result;
        result.points = take(
            a.plan.allocate<PointLoad>(sd::partition_index(ref.applicable_load_count), operation));
        bool has_gravity = false;
        auto curve_capacity = limits.flow;
        const auto add_load = [&](const CaseBeamLoad& checked) {
            if (const auto* gravity = std::get_if<schema::LoadGravity>(&checked)) {
                has_gravity = true;
                const auto value = load_series(source, gravity->acceleration, gravity_units, time,
                                               interval, limits, curve_capacity, a, m);
                for (std::size_t j = 0; j < value.size(); ++j)
                    result.gravity[j] = m.add(result.gravity[j], value[j]);
            } else if (const auto* force = std::get_if<schema::LoadPointForce>(&checked)) {
                const auto value = load_series(source, force->series, force_units, time, interval,
                                               limits, curve_capacity, a, m);
                const auto frame = force->frame.selected();
                result.points.values()[result.point_count++] =
                    qualify_point_load(source, ref, force->target.record(), value, false,
                                       frame == decltype(frame)::ItemBody, a, m);
            } else if (const auto* couple = std::get_if<schema::LoadCouple>(&checked)) {
                const auto value = load_series(source, couple->series, couple_units, time, interval,
                                               limits, curve_capacity, a, m);
                const auto frame = couple->frame.selected();
                result.points.values()[result.point_count++] =
                    qualify_point_load(source, ref, couple->target.record(), value, true,
                                       frame == decltype(frame)::ItemBody, a, m);
            } else {
                throw ArithmeticStop{FailureCode::Unsupported};
            }
        };
        const auto add_list = [&](CaseBeamLoadList loads, bool analysis_scope) {
            for (std::size_t k = 0; k < loads.size(); ++k) {
                a.visit(1);
                const auto load = take(loads.at(sd::partition_index(k))).record();
                if (!analysis_scope || case_beam_receives_analysis_load(load, ref.beam))
                    add_load(load);
            }
        };
        // The checked Case owns one LoadId namespace across both declarations.
        add_list(beam.loads, false);
        add_list(case_beam_analysis_loads(root), true);
        if (has_gravity) {
            for (std::size_t j = 0; j < result.centre.size(); ++j)
                result.centre[j] = from_case(ref.section.center[j], m);
        }
        if (model.masses.size() == 1) {
            const auto only = take(model.masses.at(0)).record();
            if (const auto* body = std::get_if<schema::MassRigid>(&only)) {
                const auto target = body->target.record().target.record();
                if (case_beam_matches_target(target, ref.beam)) {
                    const auto exact = take(case_beam_tip_body(source, root, *body, ref, a));
                    auto& tip = result.tip.emplace();
                    tip.mass = from_case(exact.mass_kg, m);
                    for (std::size_t j = 0; j < 3; ++j) {
                        tip.lever[j] = from_case(exact.centre_metres[j], m);
                        for (std::size_t k = 0; k < 3; ++k)
                            tip.inertia[j][k] =
                                from_case(exact.central_inertia_kg_m2[3 * j + k], m);
                    }
                }
                return result;
            }
        }
        if (ref.has_case_masses) {
            const auto ledger = take(case_beam_member_particles(source, model, ref, a));
            result.particles =
                take(a.plan.allocate<Particle>(sd::partition_index(ledger.size()), operation));
            for (const auto& row : ledger.values())
                if (row.beam == ref.beam)
                    result.particles.values()[result.particle_count++] = {
                        from_case(a.div(row.station_metres, ref.material_length_metres), m),
                        from_case(row.mass_kg, m)};
        }
        return result;
    }
    throw ArithmeticStop{FailureCode::StaleGeneration};
}

Quat quaternion(const sd::BeamMatrix3& exact, const JetMath& m) {
    std::array<Interval, 9> R;
    for (std::size_t i = 0; i < R.size(); ++i)
        R[i] = from_case(exact[i], m.s);
    auto sum = m.s.add(m.s.add(R[0], R[4]), R[8]);
    std::array<Interval, 4> q2{m.s.add(m.s.scalar(1), sum), {}, {}, {}};
    for (unsigned i = 0; i < 3; ++i)
        q2[i + 1] =
            m.s.add(m.s.scalar(1), m.s.subtract(m.s.product(m.s.scalar(2), R[i * 3 + i]), sum));
    const auto major =
        static_cast<unsigned>(std::ranges::max_element(q2, {}, &Interval::low) - q2.begin());
    const auto root = m.s.sqrt(q2[major]);
    const auto divisor = m.s.product(root, m.s.scalar(2));
    Quat result{};
    result[major] = constant(m.s.product(root, m.s.scalar(1, 2)));
    if (major == 0) {
        for (unsigned i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            result[i + 1] =
                constant(m.s.quotient(m.s.subtract(R[3 * k + j], R[3 * j + k]), divisor));
        }
    } else {
        const auto i = major - 1, j = (i + 1) % 3, k = (i + 2) % 3;
        result[0] = constant(m.s.quotient(m.s.subtract(R[3 * k + j], R[3 * j + k]), divisor));
        result[j + 1] = constant(m.s.quotient(m.s.add(R[3 * i + j], R[3 * j + i]), divisor));
        result[k + 1] = constant(m.s.quotient(m.s.add(R[3 * i + k], R[3 * k + i]), divisor));
    }
    return result;
}

struct StageNode {
    Quat anchor{};
    Vector theta{}, position{}, chart_spin{}, world_velocity{}, world_acceleration{};
    Vector world_angular_acceleration{};
};

Interval to_grid(const BeamMassInterval& source, const Math& math) {
    math.work.charge();
    const auto valid = [](const p1::Bound& bound) {
        const auto bits = p1::bits(bound.mantissa);
        return bits <= 256 ||
               (bits == 257 && p1::magnitude(bound.mantissa) == (p1::Integer{1} << 256));
    };
    if (!valid(source.lower) || !valid(source.upper) || p1::compare(source.lower, source.upper) > 0)
        throw ArithmeticStop{FailureCode::InvalidInput};
    const auto lower = p1::at_power(source.lower, -fraction_bits, false);
    const auto upper = p1::at_power(source.upper, -fraction_bits, true);
    if (std::max(p1::bits(lower), p1::bits(upper)) > endpoint_bits)
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    return {Endpoint{lower}, Endpoint{upper}};
}

BeamMassInterval from_grid(const Interval& source) {
    return {p1::rounded(p1::Integer{source.low}, -fraction_bits, false),
            p1::rounded(p1::Integer{source.high}, -fraction_bits, true)};
}

Interval section_pi(const Math& math) {
    // Consecutive decimal endpoints enclose pi. They bracket the Machin sum
    // independently checked by the reference generator.
    const Wide denominator = power(10, 63);
    const Wide lower{"3141592653589793238462643383279502884197169399375105820974944592"};
    return {math.scalar(lower, denominator).low, math.scalar(lower + 1, denominator).high};
}

Interval bounded_section_word(const structure::ExactRational& word,
                              const CaseBeamMassLimits& limits, const Math& m) {
    if (word.numerator_bits() > limits.maximum_exact_section_bits ||
        word.denominator_bits() > limits.maximum_exact_section_bits)
        throw ArithmeticStop{FailureCode::ResourceExceeded};
    return from_case(word, m);
}

Section projected_section(const std::array<sd::BeamCoefficient, 36>& section,
                          const CaseBeamMassLimits& limits, const Math& m) {
    Section result{};
    std::optional<Interval> pi;
    for (std::size_t i = 0; i < result.size(); ++i)
        for (std::size_t j = 0; j < result[i].size(); ++j) {
            const auto& word = section[6 * i + j];
            auto value = bounded_section_word(word.rational, limits, m);
            if (word.times_pi) {
                if (!pi)
                    pi = section_pi(m);
                value = m.product(value, *pi);
            }
            result[i][j] = value;
        }
    return result;
}

Vector interval_vector(const std::array<sd::BeamLogInterval, 3>& value, const Math& math) {
    return {constant(from_case(value[0], math)), constant(from_case(value[1], math)),
            constant(from_case(value[2], math))};
}

Vector checked_velocity(const std::array<sd::BeamLogInterval, 3>& words,
                        sd::ReferenceArithmetic& exact, const Math& m) {
    for (const auto& component : words)
        if (exact.compare(component.lower, component.upper) > 0)
            throw ArithmeticStop{FailureCode::InvalidInput};
    return interval_vector(words, m);
}

void qualify_current_geometry(const CaseBeamReferenceData& reference,
                              const CaseBeamCurrentPlacement& placement,
                              const sd::BeamLogPrecision& precision,
                              structure::PgReferenceLimits& remaining, core::ResourcePlan& plan) {
    for (std::size_t n = 0; n < placement.ends.size(); ++n) {
        const auto& pose = placement.ends[n];
        const auto chart = take(sd::beam_right_chart_jacobian(
            placement.chart_anchors[n], {pose.rotation, pose.origin_metres},
            reference.material_length_metres, precision.maximum_rotation_width_radians, remaining,
            plan));
        remaining.maximum_scalar_operations -= chart.work.scalar_operations;
        remaining.maximum_partition_visits -= chart.work.partition_visits;
    }
    const auto& first = placement.ends[0];
    const auto& last = placement.ends[1];
    const auto shape = reference.section_kind == CaseBeamSectionKind::Rectangle
                           ? sd::BeamTubeShape::Rectangle
                           : sd::BeamTubeShape::BoundingEnvelope;
    const auto qualified = take(sd::qualify_beam_reference_log(
        {first.rotation, first.origin_metres}, {last.rotation, last.origin_metres},
        reference.material_length_metres, reference.section.envelope, shape, precision, remaining,
        plan));
    remaining.maximum_scalar_operations -= qualified.work.scalar_operations;
    remaining.maximum_partition_visits -= qualified.work.partition_visits;
}

std::array<StageNode, 2> current_nodes(const CaseBeamCurrentPlacement& placement,
                                       const CaseBeamProjectedWorldVelocity& current,
                                       sd::ReferenceArithmetic& exact, const JetMath& m) {
    std::array<StageNode, 2> nodes{};
    const auto& shift = placement.ends[0].origin_metres;
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        const auto& pose = placement.ends[n];
        const auto& velocity = current.ends[n];
        auto& node = nodes[n];
        const auto frame = quaternion(pose.rotation, m);
        node.anchor = quaternion(placement.chart_anchors[n], m);
        node.theta = relative_rotation_log(node.anchor, frame, m);
        // Remove only a constant world shift; virtual velocities are unchanged.
        if (n != 0)
            for (std::size_t axis = 0; axis < 3; ++axis)
                node.position[axis] =
                    constant(from_case(exact.sub(pose.origin_metres[axis], shift[axis]), m.s));
        const auto spin =
            checked_velocity(velocity.spatial_rotation_radians_per_second, exact, m.s);
        node.chart_spin =
            inverse_right(node.theta, m.value(transpose(rotation(frame, m)), spin), m);
        node.world_velocity = checked_velocity(velocity.translation_metres_per_second, exact, m.s);
    }
    return nodes;
}

std::array<CaseBeamMassRow, 2> original_rows(const std::array<Interval, 12>& input) {
    std::array<CaseBeamMassRow, 2> output;
    for (std::size_t end = 0; end < output.size(); ++end)
        for (std::size_t axis = 0; axis < 3; ++axis) {
            output[end].world_newtons[axis] = from_grid(input[end * 6 + axis]);
            output[end].right_chart_newton_metres[axis] = from_grid(input[end * 6 + axis + 3]);
        }
    return output;
}

FiniteStage initial_direction(const std::array<StageNode, 2>& nodes,
                              const std::array<CaseBeamAccelerationDirection, 2>& action,
                              std::array<CaseBeamInitialAngularAcceleration, 2>& angular,
                              const JetMath& m) {
    FiniteStage stage{};
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        const auto& node = nodes[n];
        stage.anchor[n] = node.anchor;
        stage.theta[n] = node.theta;
        stage.r[n] = node.position;
        stage.world_v[n] = node.world_velocity;
        stage.orientation[n] = product(node.anchor, finite_rotation(node.theta, m), m);
        auto theta_path = node.theta;
        auto spin_path = node.chart_spin;
        for (std::size_t k = 0; k < 3; ++k) {
            theta_path[k][time_a] = node.chart_spin[k][0];
            spin_path[k][direction] =
                to_grid(action[n].right_chart_radians_per_second_squared[k], m.s);
            stage.world_a[n][k][direction] =
                to_grid(action[n].world_metres_per_second_squared[k], m.s);
        }
        // R^T alpha_W = d(omega_body)/dt because omega_body crosses itself.
        // Differentiate J_r(theta) qdot in time for the chart-curvature bias;
        // differentiate in the acceleration direction for the pure mass term.
        const auto angular_jet = right_action(theta_path, spin_path, m);
        Vector alpha_world{};
        for (std::size_t k = 0; k < 3; ++k) {
            stage.body_w[n][k][0] = angular_jet[k][0];
            stage.body_alpha[n][k][0] = angular_jet[k][time_a];
            stage.body_alpha[n][k][direction] = angular_jet[k][direction];
            alpha_world[k] = stage.body_alpha[n][k];
        }
        alpha_world = m.value(rotation(stage.orientation[n], m), alpha_world);
        for (std::size_t k = 0; k < 3; ++k) {
            angular[n].world_bias[k] = from_grid(alpha_world[k][0]);
            angular[n].world_direction[k] = from_grid(alpha_world[k][direction]);
        }
    }
    return stage;
}

FiniteStage apply_direction(const std::array<StageNode, 2>& nodes,
                            const CaseBeamInertiaDirection& action, const Interval& bdf_slope,
                            const JetMath& m) {
    FiniteStage stage{};
    for (std::size_t n = 0; n < nodes.size(); ++n) {
        const auto& node = nodes[n];
        const auto row = 6 * n;
        stage.anchor[n] = node.anchor;
        stage.theta[n] = node.theta;
        stage.r[n] = node.position;
        stage.world_v[n] = node.world_velocity;
        stage.world_a[n] = node.world_acceleration;
        auto chart_spin = node.chart_spin;
        auto world_alpha = node.world_angular_acceleration;
        for (std::size_t k = 0; k < 3; ++k) {
            stage.theta[n][k][direction] = to_grid(action.placement[row + k + 3], m.s);
            stage.r[n][k][direction] = to_grid(action.placement[row + k], m.s);
            stage.world_v[n][k][direction] = to_grid(action.chart_velocity[row + k], m.s);
            stage.world_a[n][k][direction] = m.s.product(bdf_slope, stage.world_v[n][k][direction]);
            chart_spin[k][direction] = to_grid(action.chart_velocity[row + k + 3], m.s);
        }

        stage.orientation[n] = product(node.anchor, finite_rotation(stage.theta[n], m), m);
        stage.body_w[n] = right_action(stage.theta[n], chart_spin, m);
        const auto R = rotation(stage.orientation[n], m);
        const auto world_w = m.value(R, stage.body_w[n]);
        for (std::size_t k = 0; k < 3; ++k)
            world_alpha[k][direction] = m.s.product(bdf_slope, world_w[k][direction]);
        stage.body_alpha[n] = m.value(transpose(R), world_alpha);
    }
    return stage;
}

struct EndpointSupportRows {
    std::array<Interval, 6> position{}, velocity{}, acceleration_rhs{};
    Section gradient{};
};

EndpointSupportRows fixed_endpoint_rows(const io::SiCase& source, const schema::Motion& motion,
                                        const CaseBeamReferenceData& ref,
                                        const CaseBeamReferenceEndpoint& pose,
                                        const sd::BeamMatrix3& anchor,
                                        const CaseBeamWorldVelocity& physical, bool orientation,
                                        sd::ReferenceArithmetic& exact, const JetMath& m) {
    const auto offset = std::get<schema::TimeSeriesConstant>(motion.translation.record());
    const auto frame = motion.origin.record();
    sd::BeamMatrix3 axes;
    sd::BeamVector origin, local;
    constexpr io::SchemaDimension dimensionless{{0, 0, 0, 0}};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto k = sd::partition_index(i);
        origin[i] = load_number(source, take(frame.origin.at(k)), metres, exact);
        local[i] = load_number(source, take(offset.value.at(k)), metres, exact);
        const auto row = take(frame.rotation.at(k));
        for (std::size_t j = 0; j < 3; ++j)
            axes[3 * i + j] =
                load_number(source, take(row.at(sd::partition_index(j))), dimensionless, exact);
    }
    sd::validate_frame(exact, {axes, origin, ref.material_length_metres});
    sd::validate_frame(exact, {pose.rotation, pose.origin_metres, ref.material_length_metres});
    sd::validate_frame(exact, {anchor, pose.origin_metres, ref.material_length_metres});
    EndpointSupportRows result;
    const auto world_velocity =
        checked_velocity(physical.translation_metres_per_second, exact, m.s);
    for (std::size_t i = 0; i < 3; ++i) {
        auto target = exact.copy(origin[i]);
        for (std::size_t j = 0; j < 3; ++j)
            target = exact.add(target, exact.mul(axes[3 * i + j], local[j]));
        result.position[i] = from_case(exact.sub(pose.origin_metres[i], target), m.s);
        result.velocity[i] = world_velocity[i][0];
        result.gradient[i][i] = m.s.scalar(1);
    }
    if (!orientation)
        return result;
    const auto A = quaternion(anchor, m);
    const auto current = quaternion(pose.rotation, m);
    const auto desired = quaternion(axes, m);
    const auto theta = relative_rotation_log(A, current, m);
    const auto evaluate = [&](const Vector& q) {
        return relative_rotation_log(desired, product(A, finite_rotation(q, m), m), m);
    };
    const auto world_spin =
        checked_velocity(physical.spatial_rotation_radians_per_second, exact, m.s);
    const auto chart_spin =
        inverse_right(theta, m.value(transpose(rotation(current, m)), world_spin), m);
    auto trajectory = theta;
    for (std::size_t k = 0; k < 3; ++k)
        trajectory[k][time_a] = trajectory[k][time_b] = chart_spin[k][0];
    const auto value = evaluate(trajectory);
    // An exact identity relative rotation has a zero logarithm. Independent
    // quaternion enclosures can otherwise widen it even at a fixed clamp.
    // Retain the chart derivatives, including the effect of a different anchor.
    const bool aligned = pose.rotation == axes;
    for (std::size_t k = 0; k < 3; ++k) {
        result.position[k + 3] = aligned ? Interval{} : value[k][0];
        result.velocity[k + 3] = value[k][time_a];
        result.acceleration_rhs[k + 3] = m.s.negate(value[k][time_a | time_b]);
    }
    for (std::size_t j = 0; j < 3; ++j) {
        auto variation = theta;
        variation[j][time_a] = m.s.scalar(1);
        const auto derivative = evaluate(variation);
        for (std::size_t k = 0; k < 3; ++k)
            result.gradient[k + 3][j + 3] = derivative[k][time_a];
    }
    return result;
}

struct InitialScales {
    SectionVector position{}, velocity{}, force{}, constraint{}, reaction{};
    Interval multiplier_work;
};

constexpr io::SchemaDimension radians{{0, 0, 0, 1}}, metres_per_second{{1, 0, -1, 0}};
constexpr io::SchemaDimension radians_per_second{{0, 0, -1, 1}};

template <class Field>
Interval positive_scale(const io::SiCase& source, Field field, io::SchemaDimension expected,
                        sd::ReferenceArithmetic& exact, const Math& m) {
    exact.charge();
    auto recipe = take(source.quantity(field)).recipe;
    const auto pi = recipe.pi_power;
    if (recipe.dimensions.exponents != expected.exponents ||
        (pi != 0 && (pi != 1 || expected.exponents[3] != 1)))
        throw ArithmeticStop{FailureCode::InvalidInput};
    if (pi != 0) {
        recipe.units.angle = io::SiAngleUnit::Radian;
        recipe.pi_power = 0;
    }
    auto value = take(io::materialize_rational(recipe, exact.leaf_limits, exact.plan));
    if (value.sign() <= 0)
        throw ArithmeticStop{FailureCode::InvalidInput};
    if (pi != 0)
        value = exact.div(value, exact.constant("180"));
    auto enclosed = from_case(value, m);
    if (pi != 0)
        enclosed = m.product(enclosed, section_pi(m));
    if (enclosed.low <= 0)
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    return enclosed;
}

template <class Field>
void fill_scales(SectionVector& target, std::size_t offset, const io::SiCase& source, Field field,
                 io::SchemaDimension dimension, sd::ReferenceArithmetic& exact, const Math& m) {
    if (field.size() != 3)
        throw ArithmeticStop{FailureCode::InvalidInput};
    for (std::size_t i = 0; i < 3; ++i) {
        auto& entry = target[offset + i];
        if (!zero(entry))
            throw ArithmeticStop{FailureCode::InvalidInput};
        entry = positive_scale(source, take(field.at(sd::partition_index(i))), dimension, exact, m);
    }
}

enum class InitialScaleScope : std::uint8_t {
    Structure,
    ForceBalance,
    SupportedForceBalance,
    PositionConstraint,
    PositionConstraintAndWorldVelocity
};

InitialScales initial_scales(const io::SiCase& source, const schema::Case& root, std::uint64_t beam,
                             sd::ReferenceArithmetic& exact, const Math& m,
                             InitialScaleScope scope) {
    InitialScales result;
    const auto declarations = root.numerics.record().scales;
    for (std::size_t i = 0; i < declarations.size(); ++i) {
        exact.visit(1);
        const auto declaration = take(declarations.at(sd::partition_index(i))).record();
        if (const auto* physical = std::get_if<schema::ScalePhysicalLayoutPolicy>(&declaration)) {
            if (scope == InitialScaleScope::ForceBalance)
                continue;
            const auto policy = physical->constraint.record();
            if (const auto* scales = std::get_if<schema::ConstraintScalePolicyPhysical>(&policy)) {
                if (scope == InitialScaleScope::Structure)
                    result.multiplier_work = positive_scale(source, scales->multiplier_work_scale,
                                                            couple_units, exact, m);
                const auto position = scales->position.record();
                if (const auto* values = std::get_if<schema::ComponentScale3Values>(&position))
                    fill_scales(result.constraint, 0, source, values->values, metres, exact, m);
                const auto orientation = scales->orientation.record();
                if (const auto* values = std::get_if<schema::ComponentScale3Values>(&orientation))
                    fill_scales(result.constraint, 3, source, values->values, radians, exact, m);
                if (scope == InitialScaleScope::Structure ||
                    scope == InitialScaleScope::SupportedForceBalance) {
                    fill_scales(result.reaction, 0, source, scales->reaction_force, force_units,
                                exact, m);
                    fill_scales(result.reaction, 3, source, scales->reaction_moment, couple_units,
                                exact, m);
                }
            }
            continue;
        }
        if (scope == InitialScaleScope::PositionConstraint)
            continue;
        const auto* uniform = std::get_if<schema::ScaleUniformComponents>(&declaration);
        if (uniform == nullptr)
            continue;
        const auto field = uniform->field.selected();
        using Tag = decltype(uniform->field.selected());
        if ((scope == InitialScaleScope::ForceBalance ||
             scope == InitialScaleScope::SupportedForceBalance) &&
            field != Tag::ItemForceBalance && field != Tag::ItemMomentBalance)
            continue;
        if (scope == InitialScaleScope::PositionConstraintAndWorldVelocity &&
            field != Tag::ItemStructuralVelocity)
            continue;
        bool selects_beam = uniform->targets.size() == 0;
        for (std::size_t j = 0; j < uniform->targets.size() && !selects_beam; ++j) {
            exact.visit(1);
            selects_beam = case_beam_matches_target(
                take(uniform->targets.at(sd::partition_index(j))).record(), beam);
        }
        if (!selects_beam)
            continue;
        switch (field) {
        case Tag::ItemBeamTranslation:
            fill_scales(result.position, 0, source, uniform->values, metres, exact, m);
            break;
        case Tag::ItemBeamRotation:
            fill_scales(result.position, 3, source, uniform->values, radians, exact, m);
            break;
        case Tag::ItemStructuralVelocity:
            fill_scales(result.velocity, 0, source, uniform->values, metres_per_second, exact, m);
            break;
        case Tag::ItemStructuralAngularVelocity:
            fill_scales(result.velocity, 3, source, uniform->values, radians_per_second, exact, m);
            break;
        case Tag::ItemForceBalance:
            fill_scales(result.force, 0, source, uniform->values, force_units, exact, m);
            break;
        case Tag::ItemMomentBalance:
            fill_scales(result.force, 3, source, uniform->values, couple_units, exact, m);
            break;
        default:
            break;
        }
    }
    if (scope == InitialScaleScope::Structure)
        for (std::size_t i = 0; i < 6; ++i)
            if (zero(result.position[i]) || zero(result.velocity[i]) || zero(result.force[i]))
                throw ArithmeticStop{FailureCode::Unsupported};
    return result;
}

Interval positive_initial_scale(const BeamMassInterval& input, const Math& m) {
    const auto enclosed = to_grid(input, m);
    if (enclosed.low <= 0)
        throw ArithmeticStop{FailureCode::InvalidInput};
    return enclosed;
}

void require_right_start(CaseFlowClockQuery at) {
    if (at.step != 0 || at.side != pchip::RequestedSide::Right)
        throw ArithmeticStop{FailureCode::InvalidInput};
}

CaseBeamInitialStateResidual check_initial_state_residuals(
    const io::SiCase& source, std::uint64_t beam, const CaseBeamFixedSupportRows& support,
    const CaseBeamInitialStateAccuracy& accuracy, sd::ReferenceArithmetic& exact, const Math& m) {
    const auto& checked = take(source.source_case()).get();
    const auto* supplied =
        std::get_if<CaseBeamExplicitSupportRateScales>(&accuracy.support_rate_scales);
    const auto scope = supplied ? InitialScaleScope::PositionConstraint
                                : InitialScaleScope::PositionConstraintAndWorldVelocity;
    const auto scales = initial_scales(source, take(checked.root()), beam, exact, m, scope);
    // N4-05 limits the original scaled position and velocity residuals.
    const auto cap = m.scalar(1, Wide{100'000'000'000ULL});
    const auto initial_tolerance = [&](const BeamMassInterval& requested) {
        const auto enclosed = to_grid(requested, m);
        if (enclosed.low < 0)
            throw ArithmeticStop{FailureCode::InvalidInput};
        return Interval{std::min(enclosed.low, cap.low), std::min(enclosed.high, cap.high)};
    };
    const auto position_tolerance = initial_tolerance(accuracy.position_fraction);
    const auto velocity_tolerance = initial_tolerance(accuracy.velocity_fraction);
    auto rate_scales = scales.velocity;
    if (supplied) {
        for (std::size_t i = 0; i < rate_scales.size(); ++i)
            rate_scales[i] = positive_initial_scale(supplied->rates[i], m);
    } else if (std::ranges::any_of(support.rows.values(),
                                   [](const auto& row) { return row.component >= 3; })) {
        const auto& rotation =
            std::get<CaseBeamCaseTranslationRateScales>(accuracy.support_rate_scales)
                .rotation_rates;
        for (std::size_t i = 0; i < rotation.size(); ++i)
            rate_scales[i + 3] = positive_initial_scale(rotation[i], m);
    }

    std::array<Interval, 2> maxima{};
    bool outside = false, indeterminate = false;
    const auto check = [&](const BeamMassInterval& residual, const Interval& scale,
                           const Interval& tolerance, Interval& maximum) {
        const auto signed_error = to_grid(residual, m);
        const auto low = std::max(signed_error.low, Endpoint{-signed_error.high});
        const Interval error{std::max(Endpoint{0}, low),
                             std::max(signed_error.high, Endpoint{-signed_error.low})};
        const auto allowed = m.product(scale, tolerance);
        outside = outside || error.low > allowed.high;
        indeterminate = indeterminate || error.high > allowed.low;
        const auto ratio = m.quotient(error, scale);
        maximum.low = std::max(maximum.low, ratio.low);
        maximum.high = std::max(maximum.high, ratio.high);
    };
    for (const auto& row : support.rows.values()) {
        const auto c = row.component;
        if (c >= scales.constraint.size() || zero(scales.constraint[c]) || zero(rate_scales[c]))
            throw ArithmeticStop{FailureCode::Unsupported};
        check(row.position, scales.constraint[c], position_tolerance, maxima[0]);
        check(row.velocity, rate_scales[c], velocity_tolerance, maxima[1]);
    }
    if (outside)
        throw ArithmeticStop{FailureCode::LinearUnconverged};
    if (indeterminate)
        throw ArithmeticStop{FailureCode::PrecisionUnresolved};
    return {from_grid(maxima[0]), from_grid(maxima[1])};
}

std::optional<CaseBeamScaledInitialBlock>
scale_initial_dense(const CaseBeamInitialStructureResult& original,
                    std::span<const CaseBeamIndependentInitialRow> independent_rows,
                    const InitialScales& scales, const Math& m, core::ResourcePlan& plan) {
    if (!original.dense_mass)
        return std::nullopt;

    constexpr auto n = original_beam_columns;
    const auto& dense = *original.dense_mass;
    const auto rows = independent_rows.size();
    if (dense.row_major.size() != n * n || dense.constraint_acceleration_scales.size() != rows)
        throw ArithmeticStop{FailureCode::InvalidInput};
    auto mass = take(plan.allocate<BeamMassInterval>(n * n, operation));
    auto constraints =
        take(plan.allocate<BeamMassInterval>(sd::partition_index(rows * n), operation));
    auto multiplier_force =
        take(plan.allocate<BeamMassInterval>(sd::partition_index(n * rows), operation));
    auto rhs = take(plan.allocate<BeamMassInterval>(sd::partition_index(n + rows), operation));
    std::array<Interval, n> column_scales;
    for (std::size_t j = 0; j < n; ++j)
        column_scales[j] = positive_initial_scale(dense.acceleration_scales[j], m);
    for (std::size_t i = 0; i < n; ++i) {
        const auto& scale = scales.force[i % 6];
        const auto& residual = original.residual_at_zero_acceleration[i / 6];
        const auto& row = i % 6 < 3 ? residual.world_newtons[i % 6]
                                    : residual.right_chart_newton_metres[i % 6 - 3];
        rhs.values()[i] = from_grid(m.negate(m.quotient(to_grid(row, m), scale)));
        for (std::size_t j = 0; j < n; ++j) {
            const auto k = i * n + j;
            const auto raw = to_grid(dense.row_major.values()[k], m);
            mass.values()[k] = from_grid(m.quotient(m.product(raw, column_scales[j]), scale));
        }
    }
    for (std::size_t i = 0; i < rows; ++i) {
        const auto scale =
            positive_initial_scale(dense.constraint_acceleration_scales.values()[i], m);
        const auto& row = independent_rows[i];
        rhs.values()[n + i] = from_grid(m.quotient(to_grid(row.acceleration_rhs, m), scale));
        for (std::size_t j = 0; j < n; ++j) {
            const auto g = to_grid(row.gradient[j], m);
            constraints.values()[i * n + j] =
                from_grid(m.quotient(m.product(g, column_scales[j]), scale));
            multiplier_force.values()[j * rows + i] =
                from_grid(m.quotient(m.product(g, scales.multiplier_work), scales.force[j % 6]));
        }
    }
    return CaseBeamScaledInitialBlock{std::move(mass), std::move(constraints),
                                      std::move(multiplier_force), std::move(rhs)};
}

std::array<BeamMassInterval, 6> publish_scales(const SectionVector& raw) {
    std::array<BeamMassInterval, 6> fields;
    std::ranges::transform(raw, fields.begin(), from_grid);
    return fields;
}

using RotationRows = Matrix<Interval, 3, 3>;

void verify_rotation_rows(const RotationRows& rotation, const Math& m) {
    Interval determinant{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        const auto minor = m.subtract(m.product(rotation[1][j], rotation[2][k]),
                                      m.product(rotation[1][k], rotation[2][j]));
        determinant = m.add(determinant, m.product(rotation[0][i], minor));
    }
    if (determinant.low <= 0 && determinant.high >= 0)
        throw ArithmeticStop{FailureCode::RankUnresolved};
}

std::array<Interval, 12>
acceleration_columns(const std::array<CaseBeamAccelerationDirection, 2>& packed, const Math& m) {
    std::array<Interval, 12> result;
    for (std::size_t n = 0; n < 2; ++n)
        for (std::size_t j = 0; j < 3; ++j) {
            result[6 * n + j] = to_grid(packed[n].world_metres_per_second_squared[j], m);
            result[6 * n + j + 3] = to_grid(packed[n].right_chart_radians_per_second_squared[j], m);
        }
    return result;
}

std::array<BeamMassInterval, 12> normalize_mass_rows(const std::array<CaseBeamMassRow, 2>& raw,
                                                     const SectionVector& scales, const Math& m) {
    std::array<BeamMassInterval, 12> result;
    for (std::size_t n = 0; n < 2; ++n)
        for (std::size_t j = 0; j < 3; ++j) {
            result[6 * n + j] =
                from_grid(m.quotient(to_grid(raw[n].world_newtons[j], m), scales[j]));
            result[6 * n + j + 3] = from_grid(
                m.quotient(to_grid(raw[n].right_chart_newton_metres[j], m), scales[j + 3]));
        }
    return result;
}

} // namespace

namespace {
core::Result<std::array<CaseBeamPhysicalNode, 2>> resolve_loaded_beam_candidate(
    const CaseBeamCurrentPlacement& start, const CaseBeamProjectedWorldVelocity& v0,
    const CaseBeamStepState* older, const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstChartCoordinates, 2>* increment,
    const std::array<CaseBeamFirstTaylorEnd, 2>* taylor, core::Precision representation,
    const CaseBeamFirstProjectionLimits& projection, const structure::PgReferenceLimits& limits,
    const CaseBeamMassLimits& mass, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<std::array<CaseBeamPhysicalNode, 2>> {
        if (step_seconds.sign() <= 0)
            throw ArithmeticStop{FailureCode::InvalidInput};
        sd::ReferenceArithmetic exact{limits, plan};
        exact.admit();
        exact.cancel();
        Counter counter{mass.cancellation, mass.maximum_scalar_work};
        const JetMath m(counter);
        const auto angle_budget = positive_initial_scale(projection.chart_rotation_radians, m.s);
        const auto speed_budget =
            positive_initial_scale(projection.world_angular_velocity_radians_per_second, m.s);
        const auto chart_cut = m.s.subtract(section_pi(m.s), m.s.scalar(1, 10000));
        const auto cut = m.s.product(chart_cut, chart_cut);
        const auto dt = from_case(step_seconds, m.s);
        const auto slope = m.s.quotient(m.s.scalar(3, 2), dt);
        const auto two_h = exact.mul(exact.constant("2"), step_seconds);
        const auto exact_slope = exact.div(exact.constant("3"), two_h);
        const auto half = exact.div(exact.constant("1"), exact.constant("2"));
        aero::detail::LocalRootScratch rounding;
        const auto project = [&](const Interval& value) {
            const auto scaled =
                aero::detail::enclose_p1_value(from_grid(value), representation, rounding);
            const auto retain = [&](double word) {
                const auto physical = std::scalbn(word, scaled.exponent());
                if (!std::isfinite(physical) || std::scalbn(physical, -scaled.exponent()) != word)
                    throw ArithmeticStop{FailureCode::PrecisionUnresolved};
                return sd::reference_binary64(exact, physical);
            };
            const auto center = scaled.center();
            if (const auto* single = std::get_if<aero::detail::SingleWord>(&center))
                return retain(single->value);
            const auto pair = std::get<aero::detail::DoubleWord>(center);
            return exact.add(retain(pair.high), retain(pair.low));
        };
        std::array<CaseBeamPhysicalNode, 2> output;
        for (std::size_t n = 0; n < output.size(); ++n) {
            auto& candidate = output[n];
            const auto& input = taylor ? (*taylor)[n].increment : (*increment)[n];
            const auto& previous = start.ends[n];
            Vector angle{};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                angle[axis] = constant(from_case(input.right_increment_radians[axis], m.s));
                candidate.pose.origin_metres[axis] =
                    exact.add(previous.origin_metres[axis], input.translation_metres[axis]);
                const auto& previous_velocity = v0.ends[n].translation_metres_per_second[axis];
                const auto past =
                    older ? exact.div(exact.sub(older->placement().ends[n].origin_metres[axis],
                                                previous.origin_metres[axis]),
                                      two_h)
                          : exact.neg(exact.mul(half, previous_velocity.lower));
                auto velocity =
                    taylor
                        ? exact.copy((*taylor)[n].world_metres_per_second[axis])
                        : exact.add(exact.mul(exact_slope, input.translation_metres[axis]), past);
                candidate.velocity.translation_metres_per_second[axis] = {exact.copy(velocity),
                                                                          std::move(velocity)};
            }
            if (m.squared_norm(angle)[0].high >= cut.low)
                throw ArithmeticStop{FailureCode::ChartSingular};

            // Normalize through the exact quaternion outer products. For BDF2,
            // first compose in the retained world frame so the denominator of
            // the new pose does not multiply the accepted pose's denominator.
            // The original retained-angle test below certifies that projection.
            const auto& anchor = older ? previous.rotation : start.chart_anchors[n];
            const auto anchor_rotor = quaternion(anchor, m);
            const auto increment_rotor = finite_rotation(angle, m);
            const auto rotor = older ? product(anchor_rotor, increment_rotor, m) : increment_rotor;
            std::array<structure::ExactRational, 4> words;
            structure::ExactRational norm;
            for (std::size_t i = 0; i < words.size(); ++i) {
                words[i] = project(rotor[i][0]);
                norm = exact.add(norm, exact.mul(words[i], words[i]));
            }
            if (norm.sign() <= 0)
                throw ArithmeticStop{FailureCode::PrecisionUnresolved};
            const auto twice = exact.div(exact.constant("2"), norm);
            const auto one = exact.constant("1");
            sd::BeamMatrix3 local;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto j = (axis + 1) % 3;
                const auto k = (axis + 2) % 3;
                const auto& q_i = words[axis + 1];
                const auto& q_j = words[j + 1];
                const auto& q_k = words[k + 1];
                local[3 * axis + axis] = exact.sub(
                    one, exact.mul(twice, exact.add(exact.mul(q_j, q_j), exact.mul(q_k, q_k))));
                local[3 * axis + j] =
                    exact.mul(twice, exact.sub(exact.mul(q_i, q_j), exact.mul(words[0], q_k)));
                local[3 * axis + k] =
                    exact.mul(twice, exact.add(exact.mul(q_i, q_k), exact.mul(words[0], q_j)));
            }
            if (older) {
                candidate.pose.rotation = std::move(local);
                for (std::size_t i = 0; i < anchor.size(); ++i)
                    candidate.anchor[i] = exact.copy(anchor[i]);
            } else {
                for (std::size_t i = 0; i < 3; ++i)
                    for (std::size_t j = 0; j < 3; ++j) {
                        structure::ExactRational value;
                        for (std::size_t k = 0; k < 3; ++k)
                            value =
                                exact.add(value, exact.mul(anchor[3 * i + k], local[3 * k + j]));
                        candidate.pose.rotation[3 * i + j] = std::move(value);
                        candidate.anchor[3 * i + j] = exact.copy(anchor[3 * i + j]);
                    }
            }

            const auto frame = quaternion(candidate.pose.rotation, m);
            const auto retained_angle = relative_rotation_log(anchor_rotor, frame, m);
            Vector past_spin;
            if (older) {
                const auto oldest_angle = relative_rotation_log(
                    anchor_rotor, quaternion(older->placement().ends[n].rotation, m), m);
                for (std::size_t axis = 0; axis < past_spin.size(); ++axis)
                    past_spin[axis] = constant(
                        m.s.quotient(oldest_angle[axis][0], m.s.product(m.s.scalar(2), dt)));
            } else {
                const auto old_world =
                    checked_velocity(v0.ends[n].spatial_rotation_radians_per_second, exact, m.s);
                const auto old_spin = m.value(transpose(rotation(anchor_rotor, m)), old_world);
                for (std::size_t axis = 0; axis < past_spin.size(); ++axis)
                    past_spin[axis] = constant(
                        m.s.subtract({}, m.s.product(m.s.scalar(1, 2), old_spin[axis][0])));
            }
            Vector chart_speed;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto error = m.s.subtract(retained_angle[axis][0], angle[axis][0]);
                if (std::max(Endpoint{-error.low}, error.high) > angle_budget.low)
                    throw ArithmeticStop{FailureCode::PrecisionUnresolved};
                chart_speed[axis] = constant(
                    taylor
                        ? from_case((*taylor)[n].right_chart_radians_per_second[axis], m.s)
                        : m.s.add(m.s.product(slope, retained_angle[axis][0]), past_spin[axis][0]));
            }
            const auto world =
                m.value(rotation(frame, m), right_action(retained_angle, chart_speed, m));
            for (std::size_t axis = 0; axis < 3; ++axis) {
                auto velocity = project(world[axis][0]);
                const auto error = m.s.subtract(world[axis][0], from_case(velocity, m.s));
                if (std::max(Endpoint{-error.low}, error.high) > speed_budget.low)
                    throw ArithmeticStop{FailureCode::PrecisionUnresolved};
                candidate.velocity.spatial_rotation_radians_per_second[axis] = {
                    exact.copy(velocity), std::move(velocity)};
            }
        }
        exact.cancel();
        return output;
    });
}

} // namespace

core::Result<std::array<CaseBeamPhysicalNode, 2>> resolve_case_beam_first_candidate(
    const CaseBeamLoadedInitial& initial, const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstChartCoordinates, 2>& increment, core::Precision representation,
    const CaseBeamFirstProjectionLimits& projection, const structure::PgReferenceLimits& limits,
    const CaseBeamMassLimits& mass, core::ResourcePlan& plan) noexcept {
    return resolve_case_beam_first_candidate(initial.state(), step_seconds, increment,
                                             representation, projection, limits, mass, plan);
}

core::Result<std::array<CaseBeamPhysicalNode, 2>> resolve_case_beam_first_candidate(
    const CaseBeamStepState& initial, const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstChartCoordinates, 2>& increment, core::Precision representation,
    const CaseBeamFirstProjectionLimits& projection, const structure::PgReferenceLimits& limits,
    const CaseBeamMassLimits& mass, core::ResourcePlan& plan) noexcept {
    if (!initial.accepted().active())
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    return resolve_loaded_beam_candidate(initial.placement(), initial.velocity(), nullptr,
                                         step_seconds, &increment, nullptr, representation,
                                         projection, limits, mass, plan);
}

core::Result<std::array<CaseBeamPhysicalNode, 2>> resolve_case_beam_bdf2_candidate(
    const CaseBeamStepState& parent, const CaseBeamStepState& older,
    const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstChartCoordinates, 2>& increment, core::Precision representation,
    const CaseBeamFirstProjectionLimits& projection, const structure::PgReferenceLimits& limits,
    const CaseBeamMassLimits& mass, core::ResourcePlan& plan) noexcept {
    if (!parent.accepted().active() || !older.accepted().active() ||
        parent.history().velocity.predecessor != older.history().velocity.accepted)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    return resolve_loaded_beam_candidate(parent.placement(), parent.velocity(), &older,
                                         step_seconds, &increment, nullptr, representation,
                                         projection, limits, mass, plan);
}

core::Result<std::array<CaseBeamPhysicalNode, 2>> realize_case_beam_first_taylor(
    const CaseBeamCurrentPlacement& start, const CaseBeamProjectedWorldVelocity& velocity,
    const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstTaylorEnd, 2>& taylor, core::Precision representation,
    const CaseBeamFirstProjectionLimits& projection, const structure::PgReferenceLimits& limits,
    const CaseBeamMassLimits& mass, core::ResourcePlan& plan) noexcept {
    if (start.target.parent.has_value() || velocity.time.step != 0 ||
        velocity.time.side != pchip::RequestedSide::Right ||
        !io::detail::same_identity(start.source, velocity.source) || start.beam != velocity.beam ||
        start.symmetry != velocity.symmetry || start.target.model != velocity.model ||
        start.target.model_generation != velocity.model_generation ||
        start.target.numerical_generation != velocity.numerical_generation ||
        start.target.payload != velocity.state_payload ||
        velocity.generations !=
            CaseBeamBdf2Generations{start.generations.reference, start.generations.precision})
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    return resolve_loaded_beam_candidate(start, velocity, nullptr, step_seconds, nullptr, &taylor,
                                         representation, projection, limits, mass, plan);
}

core::Result<CaseBeamBdf2Kinematics> evaluate_case_beam_bdf2_kinematics(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedPlacement, 2> history, const CaseFlowClockLimits& clock_limits,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamBdf2Kinematics> {
        const auto target = trial.target();
        const auto& reference = take(owner.view()).get();
        const auto binds = [&](const CaseBeamCurrentPlacement& value) {
            return value.beam == reference.beam &&
                   value.symmetry == reference.section_symmetry_policy &&
                   io::detail::same_identity(value.source, reference.case_source) &&
                   value.generations.reference == generations.reference &&
                   value.generations.precision == generations.precision &&
                   value.target.model == target.model &&
                   value.target.model_generation == target.model_generation;
        };
        if (!trial.active() || placement.target != target || placement.generations != generations ||
            !binds(placement))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        for (const auto& sample : history) {
            const auto& value = sample.placement.get();
            if (!binds(value) || value.target.payload != sample.velocity.accepted.payload ||
                value.target.numerical_generation != sample.velocity.accepted.generation ||
                value.target.parent != sample.velocity.predecessor)
                throw ArithmeticStop{FailureCode::StaleGeneration};
        }
        const std::array velocities{history[0].velocity, history[1].velocity};
        const auto bound = take(evaluate_case_beam_bdf2(
            owner, clock, trial, current, velocities,
            {generations.reference, generations.precision}, clock_limits, exact_limits, plan));
        auto geometry = exact_limits;
        geometry.maximum_scalar_operations -= bound.work.scalar_operations;
        geometry.maximum_partition_visits -= bound.work.partition_visits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);
        // Requalify both old physical orientations in the *current* chart.
        // Stored parent anchors never determine the chart in a BDF2 stencil.
        for (const auto& sample : history) {
            const auto& physical = sample.placement.get();
            for (std::size_t n = 0; n < physical.ends.size(); ++n) {
                const auto& end = physical.ends[n];
                const auto qualified = take(sd::beam_right_chart_jacobian(
                    placement.chart_anchors[n], {end.rotation, end.origin_metres},
                    reference.material_length_metres, precision.maximum_rotation_width_radians,
                    geometry, plan));
                geometry.maximum_scalar_operations -= qualified.work.scalar_operations;
                geometry.maximum_partition_visits -= qualified.work.partition_visits;
            }
        }

        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const JetMath m(counter);
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        const auto& last = history[0].placement.get();
        const auto& oldest = history[1].placement.get();
        const auto twice_step =
            exact.mul(exact.constant("2"), clock.intervals.values()[current.time.interval].step);
        const auto three = exact.constant("3");
        const auto two_h = from_case(twice_step, m.s);
        const auto nodes = current_nodes(placement, current, exact, m);
        CaseBeamBdf2Kinematics result{target, current.time};
        for (std::size_t n = 0; n < result.ends.size(); ++n) {
            const auto& node = nodes[n];
            const auto last_chart =
                relative_rotation_log(node.anchor, quaternion(last.ends[n].rotation, m), m);
            const auto oldest_chart =
                relative_rotation_log(node.anchor, quaternion(oldest.ends[n].rotation, m), m);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& x = placement.ends[n].origin_metres[axis];
                const auto& p = last.ends[n].origin_metres[axis];
                const auto& o = oldest.ends[n].origin_metres[axis];
                // Difference the physical positions exactly before evaluating a velocity.
                const auto dx = exact.sub(exact.mul(three, exact.sub(x, p)), exact.sub(p, o));
                const auto linear = m.s.subtract(from_case(exact.div(dx, twice_step), m.s),
                                                 node.world_velocity[axis][0]);
                const auto forward = m.s.subtract(node.theta[axis][0], last_chart[axis][0]);
                const auto backward = m.s.subtract(last_chart[axis][0], oldest_chart[axis][0]);
                const auto angular = m.s.subtract(
                    m.s.quotient(m.s.subtract(m.s.product(m.s.scalar(3), forward), backward),
                                 two_h),
                    node.chart_spin[axis][0]);
                result.ends[n].world_metres_per_second[axis] = from_grid(linear);
                result.ends[n].right_chart_radians_per_second[axis] = from_grid(angular);
            }
        }
        counter.charge();
        return result;
    });
}

core::Result<CaseBeamFixedSupportRows> evaluate_case_beam_fixed_supports(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamCurrentPlacement& placement, CaseBeamMassGenerations generations,
    const case_clock_detail::Grid& clock, const core::TrialState& trial,
    const CaseBeamProjectedWorldVelocity& velocity, const CaseFlowClockLimits& clock_limits,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamFixedSupportRows> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const auto& ref = take(owner.view()).get();
        const auto target = trial.target();
        const auto& checked = take(source.source_case()).get();
        if (!trial.active() || placement.target != target || placement.generations != generations ||
            placement.beam != ref.beam || placement.symmetry != ref.section_symmetry_policy ||
            !io::detail::same_identity(ref.case_source, placement.source) ||
            !io::detail::same_identity(ref.case_source, take(checked.identity())) ||
            !io::detail::same_identity(ref.case_source, clock.source) ||
            !case_beam_velocity_matches(ref, velocity,
                                        {generations.reference, generations.precision}, target,
                                        target.numerical_generation, target.payload))
            throw ArithmeticStop{FailureCode::StaleGeneration};

        auto at = take(evaluate_case_reference_clock(clock, clock, velocity.time, clock_limits,
                                                     plan, limits.cancellation));
        const auto supports = take(checked.root()).model.record().supports;
        sd::ReferenceArithmetic exact{exact_limits, plan};
        exact.admit();
        const auto visit = [&](const auto& use) {
            for (std::size_t i = 0; i < supports.size(); ++i) {
                exact.visit(1);
                const auto entry = take(supports.at(sd::partition_index(i))).record();
                if (const auto* fixed = std::get_if<schema::SupportConstraint>(&entry)) {
                    const auto point = fixed->target.record();
                    if (case_beam_matches_target(point.target.record(), ref.beam))
                        use(*fixed, point);
                } else if (const auto* trace =
                               std::get_if<schema::SupportTraceConstraint>(&entry)) {
                    if (case_beam_matches_target(trace->region.record().target.record(), ref.beam))
                        throw ArithmeticStop{FailureCode::Unsupported};
                }
            }
        };
        std::uint64_t count = 0;
        visit([&](const schema::SupportConstraint& fixed, const schema::MaterialPoint&) {
            count = sd::partition_add(count, fixed.components.size());
        });
        auto output =
            take(plan.allocate<CaseBeamFixedSupportRow>(sd::partition_index(count), operation));
        std::size_t cursor = 0;
        const JetMath m(counter);
        visit([&](const schema::SupportConstraint& fixed, const schema::MaterialPoint&) {
            const auto selection = case_beam_fixed_support_selection(source, fixed, ref, exact);
            const auto end = static_cast<std::size_t>(selection.endpoint);
            const auto value = fixed_endpoint_rows(
                source, fixed.motion.record(), ref, placement.ends[end],
                placement.chart_anchors[end], velocity.ends[end], selection.rotation, exact, m);
            for (std::size_t i = 0; i < selection.size; ++i) {
                const auto c = selection.components[i];
                auto& row = output.values()[cursor++];
                row.support = selection.support;
                row.component = c;
                row.endpoint = selection.endpoint;
                row.position = from_grid(value.position[c]);
                row.velocity = from_grid(value.velocity[c]);
                row.acceleration_rhs = from_grid(value.acceleration_rhs[c]);
                for (std::size_t j = 0; j < 6; ++j)
                    row.chart_gradient[6 * end + j] = from_grid(value.gradient[c][j]);
            }
        });
        counter.charge();
        return CaseBeamFixedSupportRows{target, std::move(at), std::move(output), exact.info(),
                                        counter.operations};
    });
}

core::Result<CaseBeamInitialStateQualification> qualify_case_beam_initial_state(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamCurrentPlacement& placement, CaseBeamMassGenerations generations,
    const case_clock_detail::Grid& clock, const core::TrialState& trial,
    const CaseBeamProjectedWorldVelocity& velocity, const CaseBeamInitialStateAccuracy& accuracy,
    const CaseFlowClockLimits& clock_limits, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInitialStateQualification> {
        require_right_start(velocity.time);
        auto support = take(evaluate_case_beam_fixed_supports(source, owner, placement, generations,
                                                              clock, trial, velocity, clock_limits,
                                                              exact_limits, limits, plan));
        auto geometry = exact_limits;
        geometry.maximum_scalar_operations -= support.geometry_work.scalar_operations;
        geometry.maximum_partition_visits -= support.geometry_work.partition_visits;
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        Counter counter{limits.cancellation, limits.maximum_scalar_work, support.used_work};
        counter.charge();
        const Math m(counter);
        const auto residual =
            check_initial_state_residuals(source, placement.beam, support, accuracy, exact, m);
        const auto work = exact.info();
        support.geometry_work.scalar_operations += work.scalar_operations;
        support.geometry_work.partition_visits += work.partition_visits;
        support.geometry_work.allocated_owned_payload_bytes += work.allocated_owned_payload_bytes;
        support.used_work = counter.operations;
        return CaseBeamInitialStateQualification{std::move(support), residual};
    });
}

core::Result<CaseBeamInitialBlock>
qualify_case_beam_initial_block(const io::SiCase& source, CaseBeamInitialStructureResult&& original,
                                const structure::PgReferenceLimits& exact_limits,
                                const CaseBeamMassLimits& limits,
                                core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInitialBlock> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const auto& checked = take(source.source_case()).get();
        if (!io::detail::same_identity(take(checked.identity()), original.source))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const Math m(counter);
        sd::ReferenceArithmetic exact{exact_limits, plan};
        exact.admit();
        const auto scales = initial_scales(source, take(checked.root()), original.beam, exact, m,
                                           InitialScaleScope::Structure);
        const auto rows = original.constraints.rows.values();
        if (rows.size() > 12)
            throw ArithmeticStop{FailureCode::RankUnresolved};
        if (!rows.empty() && zero(scales.multiplier_work))
            throw ArithmeticStop{FailureCode::Unsupported};
        auto normalized = take(plan.allocate<CaseBeamIndependentInitialRow>(
            sd::partition_index(rows.size()), operation));
        auto independent =
            take(plan.allocate<std::size_t>(sd::partition_index(rows.size()), operation));
        std::array<unsigned, 2> occupied{};
        std::array<RotationRows, 2> rotation{};
        const auto a = acceleration_columns(original.acceleration_direction, m);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& row = rows[i];
            if (row.endpoint >= 2 || row.component >= 6)
                throw ArithmeticStop{FailureCode::InvalidInput};
            const auto n = static_cast<std::size_t>(row.endpoint);
            const auto axis = row.component;
            const auto bit = 1U << axis;
            if ((occupied[n] & bit) != 0)
                throw ArithmeticStop{FailureCode::RankUnresolved};
            occupied[n] |= bit;
            const auto& scale = scales.constraint[axis];
            if (zero(scale))
                throw ArithmeticStop{FailureCode::Unsupported};
            auto& out = normalized.values()[i];
            out.original_scale = from_grid(scale);
            out.position = from_grid(m.quotient(to_grid(row.position, m), scale));
            out.velocity = from_grid(m.quotient(to_grid(row.velocity, m), scale));
            out.acceleration_rhs = from_grid(m.quotient(to_grid(row.acceleration_rhs, m), scale));
            Interval constraint_action{};
            for (std::size_t j = 0; j < a.size(); ++j) {
                const auto g = m.quotient(to_grid(row.chart_gradient[j], m), scale);
                const bool own_column =
                    axis < 3 ? j == 6 * n + axis : j >= 6 * n + 3 && j < 6 * n + 6;
                if ((!own_column && !zero(g)) || (axis < 3 && own_column && g.low <= 0))
                    throw ArithmeticStop{FailureCode::RankUnresolved};
                out.gradient[j] = from_grid(g);
                constraint_action = m.add(constraint_action, m.product(g, a[j]));
                if (axis >= 3 && j >= 6 * n + 3 && j < 6 * n + 6)
                    rotation[n][axis - 3][j - (6 * n + 3)] = g;
            }
            out.acceleration_action = from_grid(constraint_action);
            independent.values()[i] = i;
        }
        // Different endpoints and Cartesian axes have disjoint original columns.
        // A complete Log rotation triple is locally invertible in its qualified chart.
        constexpr unsigned all_rotation = 0b111000;
        for (std::size_t n = 0; n < occupied.size(); ++n) {
            const auto angular = occupied[n] & all_rotation;
            if (angular != 0 && angular != all_rotation)
                throw ArithmeticStop{FailureCode::RankUnresolved};
            if (angular != 0)
                verify_rotation_rows(rotation[n], m);
        }
        const CaseBeamInitialScales published{
            publish_scales(scales.position), publish_scales(scales.velocity),
            publish_scales(scales.force), publish_scales(scales.reaction),
            from_grid(scales.multiplier_work)};
        const auto scaled_mass = normalize_mass_rows(original.mass_action, scales.force, m);
        const auto scaled_residual =
            normalize_mass_rows(original.residual_at_zero_acceleration, scales.force, m);
        auto scaled_dense = scale_initial_dense(original, normalized.values(), scales, m, plan);
        counter.charge();
        return CaseBeamInitialBlock{
            std::move(original), published,       std::move(normalized), std::move(independent),
            scaled_mass,         scaled_residual, counter.operations,    std::move(scaled_dense)};
    });
}

CaseBeamJ1Rows::CaseBeamJ1Rows(const CaseBeamInitialStructureResult& original, Enclosures&& mass,
                               Enclosures&& constraint, Enclosures&& force, Enclosures&& rhs,
                               core::PlannedBuffer<std::size_t>&& independent,
                               const std::array<BeamMassInterval, 12>& acceleration_scales,
                               const std::array<BeamMassInterval, 12>& force_scales,
                               core::PlannedBuffer<BeamMassInterval>&& constraint_scales,
                               core::PlannedBuffer<BeamMassInterval>&& original_constraint_scales,
                               const BeamMassInterval& multiplier_work) noexcept
    : source_(original.source),
      target_(original.constraints.target),
      clock_(original.constraints.time.address),
      beam_(original.beam),
      qualified_state_(original.qualified_state),
      mass_(std::move(mass)),
      constraint_(std::move(constraint)),
      force_(std::move(force)),
      rhs_(std::move(rhs)),
      independent_(std::move(independent)),
      acceleration_scales_(acceleration_scales),
      force_scales_(force_scales),
      constraint_scales_(std::move(constraint_scales)),
      original_constraint_scales_(std::move(original_constraint_scales)),
      multiplier_work_(multiplier_work) {
    const auto rows = original.constraints.rows.values();
    for (std::size_t i = 0; i < rows.size(); ++i)
        support_sites_[i] = {rows[i].support, rows[i].endpoint, rows[i].component};
}

J1InitialRows CaseBeamJ1Rows::structure() const& noexcept {
    J1InitialRows result{};
    result.layout = {acceleration_scales_.size(), 0, rhs_.size()};
    result.mass = mass_.values();
    result.constraint = constraint_.values();
    result.force = force_.values();
    result.acceleration_rhs = rhs_.values();
    result.independent_constraints = independent_.values();
    return result;
}

CaseBeamJ1Scales CaseBeamJ1Rows::scales() const& noexcept {
    return {acceleration_scales_, force_scales_, constraint_scales_.values(),
            original_constraint_scales_.values(), multiplier_work_};
}

core::Result<J1InitialRows> CaseBeamJ1Rows::bind(J1InitialRows rows,
                                                 const io::SchemaIdentity& source,
                                                 const core::EvaluationTarget& target,
                                                 const CaseFlowClockQuery& at) const& noexcept {
    if (!io::detail::same_identity(source_, source) || target != target_ ||
        at.stamp != clock_.stamp || at.interval != clock_.interval || at.step != clock_.step ||
        at.side != clock_.side)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    if (!qualified_state_ || mass_.size() == 0 ||
        rows.layout.acceleration != acceleration_scales_.size() || rows.layout.constraint != 0 ||
        rows.mass.size() != 0 || rows.constraint.size() != 0 || rows.force.size() != 0 ||
        rows.acceleration_rhs.size() != 0 || rows.independent_constraints || rows.cartesian_mass ||
        rows.cartesian_constraints)
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    const auto structural = structure();
    rows.layout.constraint = structural.layout.constraint;
    rows.mass = structural.mass;
    rows.constraint = structural.constraint;
    rows.force = structural.force;
    rows.acceleration_rhs = structural.acceleration_rhs;
    rows.independent_constraints = structural.independent_constraints;
    return rows;
}

core::Result<CaseBeamJ1Rows> project_case_beam_j1_rows(const CaseBeamInitialBlock& block,
                                                       const CaseBeamMassLimits& limits,
                                                       core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamJ1Rows> {
        constexpr std::size_t columns = 12, axes = 3;
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const auto count = block.original.constraints.rows.size();
        const auto& dense = block.original.dense_mass;
        if (!dense || count > columns || block.independent.size() != count ||
            block.normalized.size() != count || dense->row_major.size() != columns * columns ||
            dense->constraint_acceleration_scales.size() != count)
            throw ArithmeticStop{FailureCode::InvalidInput};
        if (!aero::detail::p1_environment_supported())
            throw ArithmeticStop{FailureCode::PrecisionUnsupported};
        using Slot = std::optional<aero::detail::ScaledEnclosure>;
        const auto allocate = [&](std::size_t size) {
            return take(plan.allocate<Slot>(sd::partition_index(size), operation));
        };
        auto mass = allocate(columns * columns);
        auto constraint = allocate(count * columns);
        auto force = allocate(columns);
        auto rhs = allocate(count);
        auto independent = take(plan.allocate<std::size_t>(sd::partition_index(count), operation));
        auto constraint_scales =
            take(plan.allocate<BeamMassInterval>(sd::partition_index(count), operation));
        auto original_constraint_scales =
            take(plan.allocate<BeamMassInterval>(sd::partition_index(count), operation));
        std::array<BeamMassInterval, columns> force_scales;
        const Math m(counter);
        aero::detail::LocalRootScratch rounding;
        const auto pack = [&](const BeamMassInterval& interval) {
            counter.charge();
            return aero::detail::enclose_p1_value(interval, core::Precision::TwoWord, rounding);
        };
        for (std::size_t i = 0; i < mass.size(); ++i)
            mass.values()[i].emplace(pack(dense->row_major.values()[i]));
        for (std::size_t i = 0; i < columns; ++i) {
            const auto component = i % (2 * axes);
            const auto& end = block.original.residual_at_zero_acceleration[i / (2 * axes)];
            const auto& value = component < axes ? end.world_newtons[component]
                                                 : end.right_chart_newton_metres[component - axes];
            force.values()[i].emplace(pack(from_grid(m.negate(to_grid(value, m)))));
            force_scales[i] = block.scales.force[component];
        }
        for (std::size_t i = 0; i < count; ++i) {
            const auto& row = block.normalized.values()[i];
            if (block.independent.values()[i] != i)
                throw ArithmeticStop{FailureCode::RankUnresolved};
            independent.values()[i] = i;
            constraint_scales.values()[i] = dense->constraint_acceleration_scales.values()[i];
            original_constraint_scales.values()[i] = row.original_scale;
            rhs.values()[i].emplace(pack(row.acceleration_rhs));
            for (std::size_t j = 0; j < columns; ++j)
                constraint.values()[i * columns + j].emplace(pack(row.gradient[j]));
        }
        counter.charge();
        return CaseBeamJ1Rows{block.original,
                              std::move(mass),
                              std::move(constraint),
                              std::move(force),
                              std::move(rhs),
                              std::move(independent),
                              dense->acceleration_scales,
                              force_scales,
                              std::move(constraint_scales),
                              std::move(original_constraint_scales),
                              block.scales.multiplier_work};
    });
}

core::Result<std::array<CaseBeamMassRow, 2>>
apply_case_beam_initial_multipliers(const CaseBeamInitialBlock& block,
                                    std::span<const BeamMassInterval> multipliers,
                                    const CaseBeamMassLimits& limits) noexcept {
    return guarded([&]() -> core::Result<std::array<CaseBeamMassRow, 2>> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const auto rows = block.normalized.values();
        if (multipliers.size() != rows.size())
            throw ArithmeticStop{FailureCode::InvalidInput};
        const Math m(counter);
        const auto scale = to_grid(block.scales.multiplier_work, m);
        std::array<Interval, 12> force{};
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto work = m.product(to_grid(multipliers[i], m), scale);
            for (std::size_t j = 0; j < force.size(); ++j)
                force[j] = m.add(force[j], m.product(work, to_grid(rows[i].gradient[j], m)));
        }
        return original_rows(force);
    });
}

struct CaseBeamInertiaWorkspace::Data {
    std::array<Interval, working_intervals> work;
    std::array<Interval, virtual_work_columns> convolution;
    std::array<RawCell, virtual_work_columns> accumulator;
};

struct CaseBeamConstitutiveReference::Data {
    std::optional<io::SchemaIdentity> source;
    std::optional<CaseBeamBdf2Generations> generations;
    std::uint64_t beam{};
    sd::BeamSectionSymmetry symmetry{};
    ConstitutiveLaw law{};

    [[nodiscard]] bool binds(const io::SchemaIdentity& case_source, std::uint64_t member,
                             sd::BeamSectionSymmetry policy,
                             CaseBeamMassGenerations requested) const noexcept {
        return source && io::detail::same_identity(*source, case_source) && beam == member &&
               symmetry == policy &&
               generations == CaseBeamBdf2Generations{requested.reference, requested.precision};
    }
};

struct CaseBeamInertiaNewton::Data {
    std::optional<io::SchemaIdentity> source;
    std::uint64_t beam{};
    sd::BeamSectionSymmetry symmetry{};
    std::optional<core::EvaluationTarget> target;
    std::optional<CaseFlowClockQuery> clock;
    std::optional<CaseBeamMassGenerations> generations;
    std::array<StageNode, 2> nodes{};
    Section section{};
    Interval material_length, bdf_slope;
    std::optional<PrescribedLoads> loads;
    std::optional<CaseBeamBdf2Kinematics> first_kinematic;
    bool has_loads{};
};

CaseBeamConstitutiveReference::CaseBeamConstitutiveReference(
    core::PlannedBuffer<Data>&& data) noexcept
    : data_(std::move(data)) {}
CaseBeamConstitutiveReference::CaseBeamConstitutiveReference(
    CaseBeamConstitutiveReference&&) noexcept = default;
CaseBeamConstitutiveReference&
CaseBeamConstitutiveReference::operator=(CaseBeamConstitutiveReference&&) noexcept = default;
CaseBeamConstitutiveReference::~CaseBeamConstitutiveReference() = default;

core::Result<CaseBeamConstitutiveReference> CaseBeamConstitutiveReference::prepare(
    const CaseBeamReference& owner, CaseBeamBdf2Generations generations,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamConstitutiveReference> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const auto& reference = take(owner.view()).get();
        const auto log =
            take(qualify_case_beam_reference_log(owner, precision, exact_limits, plan));
        auto storage = take(plan.allocate<Data>(1, operation));
        auto& data = storage.values().front();
        data.source = reference.case_source;
        data.generations = generations;
        data.beam = reference.beam;
        data.symmetry = reference.section_symmetry_policy;
        const Math m(counter);
        const auto length = from_case(reference.material_length_metres, m);
        data.law.stiffness = projected_section(reference.section.stiffness, limits, m);
        for (std::size_t i = 0; i < 6; ++i) {
            const auto& component = i < 3 ? log.translation_metres[i] : log.rotation_radians[i - 3];
            data.law.relaxed_strain[i] = m.add(m.quotient(from_case(component, m), length),
                                               from_case(reference.initial_strain[i], m));
            for (std::size_t j = 0; j < 6; ++j)
                data.law.viscosity[i][j] =
                    bounded_section_word(reference.viscosity[6 * i + j], limits, m);
        }
        data.law.residual_energy = from_case(reference.residual_energy_per_metre, m);
        counter.charge();
        return CaseBeamConstitutiveReference{std::move(storage)};
    });
}

CaseBeamInertiaWorkspace::CaseBeamInertiaWorkspace(core::PlannedBuffer<Data>&& data) noexcept
    : data_(std::move(data)) {}
CaseBeamInertiaWorkspace::CaseBeamInertiaWorkspace(CaseBeamInertiaWorkspace&&) noexcept = default;
CaseBeamInertiaWorkspace&
CaseBeamInertiaWorkspace::operator=(CaseBeamInertiaWorkspace&&) noexcept = default;
CaseBeamInertiaWorkspace::~CaseBeamInertiaWorkspace() = default;

core::Result<CaseBeamInertiaWorkspace>
CaseBeamInertiaWorkspace::create(core::ResourcePlan& plan) noexcept {
    auto data = plan.allocate<Data>(1, operation);
    if (!data)
        return std::unexpected(data.error());
    return CaseBeamInertiaWorkspace{std::move(*data)};
}

CaseBeamInertiaNewton::CaseBeamInertiaNewton(core::PlannedBuffer<Data>&& data) noexcept
    : data_(std::move(data)) {}
CaseBeamInertiaNewton::CaseBeamInertiaNewton(CaseBeamInertiaNewton&&) noexcept = default;
CaseBeamInertiaNewton& CaseBeamInertiaNewton::operator=(CaseBeamInertiaNewton&&) noexcept = default;
CaseBeamInertiaNewton::~CaseBeamInertiaNewton() = default;

core::Result<CaseBeamInertiaNewton> CaseBeamInertiaNewton::prepare(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedWorldVelocity> history, const CaseFlowClockLimits& clock_limits,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, core::ResourcePlan& plan,
    const io::SiCase* load_source) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInertiaNewton> {
        const auto physical = take(evaluate_case_beam_bdf2(
            owner, clock, trial, current, history, {generations.reference, generations.precision},
            clock_limits, exact_limits, plan));
        auto geometry = exact_limits;
        geometry.maximum_scalar_operations -= physical.work.scalar_operations;
        geometry.maximum_partition_visits -= physical.work.partition_visits;
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        const Math arithmetic(counter);
        std::array<CaseBeamWorldAccelerationBounds, 2> acceleration;
        for (std::size_t n = 0; n < acceleration.size(); ++n)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                acceleration[n].translation_metres_per_second_squared[axis] = from_grid(from_case(
                    physical.ends[n].translation_metres_per_second_squared[axis], arithmetic));
                acceleration[n].spatial_rotation_radians_per_second_squared[axis] = from_grid(
                    from_case(physical.ends[n].spatial_rotation_radians_per_second_squared[axis],
                              arithmetic));
            }
        auto remain = limits;
        remain.maximum_scalar_work -= counter.operations;
        return prepare_at_acceleration(owner, placement, generations, clock, trial, current,
                                       acceleration, clock_limits, precision, geometry, remain,
                                       plan, load_source);
    });
}

core::Result<CaseBeamRestOperators> CaseBeamInertiaNewton::linearize_rest(
    const io::SiCase& source, const CaseBeamLoadedInitial& initial, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, CaseBeamMassGenerations generations,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    const auto& state = initial.state();
    if (!state.accepted().active() ||
        initial.physical().supports.target != state.placement().target)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    std::uint64_t used{};
    return stationary_member(source, state.placement(), state.velocity(), owner, constitutive,
                             generations, precision, exact_limits, limits, workspace, plan, used,
                             nullptr);
}

core::Result<CaseBeamRestOperators> CaseBeamInertiaNewton::stationary_member(
    const io::SiCase& source, const CaseBeamCurrentPlacement& placement,
    const CaseBeamProjectedWorldVelocity& velocity, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, CaseBeamMassGenerations generations,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan,
    std::uint64_t& used, const CaseBeamRestOperators* repeated,
    const core::EvaluationTarget* balanced) noexcept {
    return guarded([&]() -> core::Result<CaseBeamRestOperators> {
        const auto& reference = take(owner.view()).get();
        const auto& schema = take(source.source_case()).get();
        const auto root = take(schema.root());
        if (placement.generations != generations ||
            !io::detail::same_identity(placement.source, reference.case_source) ||
            !io::detail::same_identity(placement.source, take(schema.identity())) ||
            placement.beam != reference.beam || constitutive.data_.size() != 1 ||
            workspace.data_.size() != 1)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const auto& law = constitutive.data_.values().front();
        if (!law.binds(reference.case_source, reference.beam, reference.section_symmetry_policy,
                       generations))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        // A cut of a loaded chain need not be in balance separately. The
        // caller has checked the assembled residual on these exact trials.
        if (balanced && (*balanced != placement.target || repeated))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        if (!balanced && reference.applicable_load_count != 0)
            throw ArithmeticStop{FailureCode::Unsupported};
        for (std::size_t n = 0; n < velocity.ends.size(); ++n)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& end = velocity.ends[n];
                const auto& v = end.translation_metres_per_second[axis];
                const auto& w = end.spatial_rotation_radians_per_second[axis];
                if (v.lower.sign() != 0 || v.upper.sign() != 0 || w.lower.sign() != 0 ||
                    w.upper.sign() != 0)
                    throw ArithmeticStop{FailureCode::Unsupported};
            }
        auto geometry = exact_limits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        const JetMath m(counter);
        const auto nodes = current_nodes(placement, velocity, exact, m);
        const auto section = projected_section(reference.section.spatial_inertia, limits, m.s);
        auto& buffers = workspace.data_.values().front();
        Polynomials polynomials{m,
                                {buffers.convolution, buffers.accumulator},
                                {buffers.work},
                                from_case(reference.material_length_metres, m.s)};
        constexpr auto n = original_beam_columns;
        auto stiffness = take(plan.allocate<BeamMassInterval>(n * n, operation));
        auto mass = take(plan.allocate<BeamMassInterval>(n * n, operation));
        auto damping = take(plan.allocate<BeamMassInterval>(n * n, operation));
        const auto base = apply_direction(nodes, {}, {}, m);
        if (!repeated) {
            const auto physical_mass = assemble_mass_columns(base, section, polynomials, plan);
            std::ranges::transform(physical_mass, mass.values().begin(), from_grid);
        }
        const auto equilibrium =
            section_response(law.law, beam_motion(base, m), polynomials.material_length, m.s);
        const auto scales = initial_scales(source, root, placement.beam, exact, m.s,
                                           InitialScaleScope::ForceBalance);
        const auto case_tolerance =
            positive_scale(source, root.numerics.record().newton.record().absolute,
                           io::SchemaDimension{}, exact, m.s);
        const auto tolerance =
            std::min(case_tolerance.low, m.s.scalar(1, Wide{10'000'000'000ULL}).low);
        std::array<SectionVector, n> integrated_strain{};
        for (std::size_t i = 0; i < n; ++i) {
            const auto pose = virtual_column(base, static_cast<unsigned>(i), m);
            const auto force = constitutive_row(pose, equilibrium, m.s, false).force;
            integrated_strain[i] = relative_strain_component(pose, time_a);
            const auto permitted = m.s.product(scales.force[i % 6], {tolerance, tolerance});
            if (permitted.low <= 0)
                throw ArithmeticStop{FailureCode::InvalidInput};
            if (!balanced && (force.high > permitted.low || -force.low > permitted.low))
                throw ArithmeticStop{FailureCode::LinearUnconverged};
        }
        if (repeated) {
            counter.charge(3 * n * n);
            std::ranges::copy(repeated->mass.values(), mass.values().begin());
            std::ranges::copy(repeated->damping.values(), damping.values().begin());
            std::ranges::copy(repeated->stiffness.values(), stiffness.values().begin());
            used = counter.operations;
            return CaseBeamRestOperators{placement.target, std::move(stiffness), std::move(mass),
                                         std::move(damping)};
        }
        for (std::size_t column = 0; column < n; ++column) {
            // SI-D05: the relative Log variation is L B. Thus the velocity
            // derivative is (L B)^T D (L B) / L, on the original rows.
            auto rate = integrated_strain[column];
            for (auto& value : rate)
                value = m.s.quotient(value, polynomials.material_length);
            const auto force_rate = section_product(law.law.viscosity, rate, m.s);
            CaseBeamInertiaDirection seed{};
            seed.placement[column] = p1::integer(1);
            const auto stage = apply_direction(nodes, seed, {}, m);
            const auto response =
                section_response(law.law, beam_motion(stage, m), polynomials.material_length, m.s);
            for (std::size_t row = 0; row < n; ++row) {
                damping.values()[row * n + column] =
                    from_grid(section_product(integrated_strain[row], force_rate, m.s));
                const auto virtual_pose = virtual_column(stage, static_cast<unsigned>(row), m);
                stiffness.values()[row * n + column] =
                    from_grid(constitutive_row(virtual_pose, response, m.s, true).tangent);
            }
        }
        counter.charge();
        used = counter.operations;
        return CaseBeamRestOperators{placement.target, std::move(stiffness), std::move(mass),
                                     std::move(damping)};
    });
}

core::Result<CaseBeamInertiaNewton> CaseBeamInertiaNewton::prepare_first(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const CaseBeamStepState& initial, const CaseBeamInitialAccelerationBalance& balance,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan, const io::SiCase& source) noexcept {
    const auto& start = initial.placement();
    const auto& v0 = initial.velocity();
    const auto& resolved = balance.supports.time.address;
    if (!initial.accepted().active() || balance.supports.target != start.target ||
        resolved.stamp != v0.time.stamp || resolved.interval != v0.time.interval ||
        resolved.step != v0.time.step || resolved.side != v0.time.side)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    return prepare_first_with_history(owner, placement, generations, clock, trial, current, start,
                                      v0, initial.history().velocity.accepted,
                                      balance.supports.time.seconds, balance.physical_world,
                                      clock_limits, precision, exact_limits, limits, plan, source);
}

core::Result<CaseBeamInertiaNewton> CaseBeamInertiaNewton::prepare_first_with_history(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const CaseBeamCurrentPlacement& start, const CaseBeamProjectedWorldVelocity& v0,
    core::ParentIdentity stamp, const structure::ExactRational& initial_seconds,
    const std::array<CaseBeamWorldAccelerationBounds, 2>& initial_acceleration,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan, const io::SiCase& source) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInertiaNewton> {
        const auto target = trial.target();
        const auto& reference = take(owner.view()).get();
        if (!trial.active() || target.parent != stamp ||
            start.target.parent.has_value() != (v0.time.interval != 0) ||
            placement.target != target || placement.generations != generations ||
            start.generations != generations || placement.chart_anchors != start.chart_anchors ||
            placement.beam != reference.beam ||
            placement.symmetry != reference.section_symmetry_policy ||
            !io::detail::same_identity(placement.source, reference.case_source) ||
            !io::detail::same_identity(clock.source, reference.case_source) ||
            current.time.stamp != v0.time.stamp || current.time.interval != v0.time.interval ||
            current.time.step != 1 || v0.time.step != 0 ||
            v0.time.side != pchip::RequestedSide::Right)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const CaseBeamBdf2Generations velocity_generations{generations.reference,
                                                           generations.precision};
        if (!case_beam_velocity_matches(reference, current, velocity_generations, target,
                                        target.numerical_generation, target.payload) ||
            !case_beam_velocity_matches(reference, v0, velocity_generations, target,
                                        stamp.generation, stamp.payload))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const auto new_time = take(evaluate_case_reference_clock(
            clock, clock, current.time, clock_limits, plan, limits.cancellation));
        auto geometry = exact_limits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        const auto h = exact.sub(new_time.seconds, initial_seconds);
        if (h.sign() <= 0 || h != clock.intervals.values()[current.time.interval].step)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        const JetMath m(counter);
        const auto step = from_case(h, m.s);
        const auto three = m.s.scalar(3);
        const auto twice_h = m.s.product(m.s.scalar(2), step);
        const auto starter = [&](const Interval& now, const Interval& old, const Interval& rate) {
            // (3 x_1 - 4 x_0 + (x_0 - h derivative_0)) / (2 h).
            return m.s.quotient(
                m.s.subtract(m.s.product(three, m.s.subtract(now, old)), m.s.product(step, rate)),
                twice_h);
        };
        auto kinematic = CaseBeamBdf2Kinematics{target, current.time};
        std::array<CaseBeamWorldAccelerationBounds, 2> acceleration;
        const auto trial_nodes = current_nodes(placement, current, exact, m);
        const auto initial_nodes = current_nodes(start, v0, exact, m);
        for (std::size_t n = 0; n < acceleration.size(); ++n)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& dv = initial_acceleration[n];
                const auto& now = trial_nodes[n];
                const auto& old = initial_nodes[n];
                const auto& before = v0.ends[n];
                const auto& after = current.ends[n];
                acceleration[n].translation_metres_per_second_squared[axis] = from_grid(
                    starter(now.world_velocity[axis][0], old.world_velocity[axis][0],
                            to_grid(dv.translation_metres_per_second_squared[axis], m.s)));
                acceleration[n].spatial_rotation_radians_per_second_squared[axis] = from_grid(
                    starter(from_case(after.spatial_rotation_radians_per_second[axis], m.s),
                            from_case(before.spatial_rotation_radians_per_second[axis], m.s),
                            to_grid(dv.spatial_rotation_radians_per_second_squared[axis], m.s)));
                const auto dx = from_case(exact.sub(placement.ends[n].origin_metres[axis],
                                                    start.ends[n].origin_metres[axis]),
                                          m.s);
                kinematic.ends[n].world_metres_per_second[axis] = from_grid(m.s.subtract(
                    starter(dx, {}, old.world_velocity[axis][0]), now.world_velocity[axis][0]));
                kinematic.ends[n].right_chart_radians_per_second[axis] = from_grid(m.s.subtract(
                    starter(now.theta[axis][0], old.theta[axis][0], old.chart_spin[axis][0]),
                    now.chart_spin[axis][0]));
            }
        const auto consumed = exact.info();
        geometry.maximum_scalar_operations -= consumed.scalar_operations;
        geometry.maximum_partition_visits -= consumed.partition_visits;
        auto remaining = limits;
        remaining.maximum_scalar_work -= counter.operations;
        auto result = take(prepare_at_acceleration(owner, placement, generations, clock, trial,
                                                   current, acceleration, clock_limits, precision,
                                                   geometry, remaining, plan, &source));
        result.data_.values().front().first_kinematic.emplace(std::move(kinematic));
        return result;
    });
}

core::Result<CaseBeamBdf2Kinematics>
CaseBeamInertiaNewton::first_kinematics(const core::TrialState& trial) const noexcept {
    if (data_.size() != 1 || !trial.active())
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    const auto entries = data_.values();
    const auto& measured = entries.front().first_kinematic;
    if (!measured || measured->target != trial.target())
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    return *measured;
}

core::Result<CaseBeamInertiaNewton> CaseBeamInertiaNewton::prepare_at_acceleration(
    const CaseBeamReference& owner, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const std::array<CaseBeamWorldAccelerationBounds, 2>& acceleration,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan, const io::SiCase* load_source) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInertiaNewton> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        const auto& reference = take(owner.view()).get();
        if (!trial.active() || placement.target != trial.target() ||
            placement.generations != generations || placement.beam != reference.beam ||
            placement.symmetry != reference.section_symmetry_policy ||
            !io::detail::same_identity(placement.source, reference.case_source))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        auto geometry = exact_limits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);

        auto storage = take(plan.allocate<Data>(1, operation));
        auto& data = storage.values().front();
        data.source = reference.case_source;
        data.beam = reference.beam;
        data.symmetry = reference.section_symmetry_policy;
        data.target = trial.target();
        data.clock = current.time;
        data.generations = generations;
        const JetMath m(counter);
        data.material_length = from_case(reference.material_length_metres, m.s);
        const auto dt = from_case(clock.intervals.values()[current.time.interval].step, m.s);
        data.bdf_slope = m.s.quotient(m.s.scalar(3, 2), dt);

        data.section = projected_section(reference.section.spatial_inertia, limits, m.s);
        data.has_loads = reference.applicable_load_count != 0 || reference.has_case_masses;
        if (reference.has_case_masses && !load_source)
            throw ArithmeticStop{FailureCode::Unsupported};
        if (data.has_loads && load_source != nullptr) {
            const auto time = take(evaluate_case_reference_clock(
                clock, clock, current.time, clock_limits, plan, limits.cancellation));
            sd::ReferenceArithmetic load_math{geometry, plan};
            load_math.admit();
            data.loads.emplace(qualify_loads(*load_source, reference, time,
                                             clock.intervals.values()[current.time.interval],
                                             clock_limits.fields, load_math, m.s));
            geometry.maximum_scalar_operations -= load_math.info().scalar_operations;
            geometry.maximum_partition_visits -= load_math.info().partition_visits;
        }

        sd::ReferenceArithmetic exact{geometry, plan};
        data.nodes = current_nodes(placement, current, exact, m);
        for (std::size_t n = 0; n < data.nodes.size(); ++n)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                data.nodes[n].world_acceleration[axis] = constant(
                    to_grid(acceleration[n].translation_metres_per_second_squared[axis], m.s));
                data.nodes[n].world_angular_acceleration[axis] = constant(to_grid(
                    acceleration[n].spatial_rotation_radians_per_second_squared[axis], m.s));
            }
        counter.charge();
        return CaseBeamInertiaNewton{std::move(storage)};
    });
}

core::Result<CaseBeamInitialStructureResult> CaseBeamInertiaNewton::evaluate_initial(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const std::array<CaseBeamAccelerationDirection, 2>& acceleration_direction,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan,
    const CaseBeamInitialDenseScales* dense_scales,
    const CaseBeamInitialStateAccuracy* state_accuracy,
    const std::array<BeamMassInterval, 12>* stationary_seed) noexcept {
    auto geometry = exact_limits;
    return evaluate_acceleration_balance(source, owner, constitutive, placement, generations, clock,
                                         trial, current, acceleration_direction, clock_limits,
                                         precision, geometry, limits, workspace, plan, dense_scales,
                                         state_accuracy, false, stationary_seed);
}

core::Result<CaseBeamInitialStructureResult> CaseBeamInertiaNewton::evaluate_acceleration_balance(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const std::array<CaseBeamAccelerationDirection, 2>& acceleration_direction,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan,
    const CaseBeamInitialDenseScales* dense_scales,
    const CaseBeamInitialStateAccuracy* state_accuracy, bool require_free_beam,
    const std::array<BeamMassInterval, 12>* stationary_seed) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInitialStructureResult> {
        const auto& reference = take(owner.view()).get();
        if (constitutive.data_.size() != 1 || workspace.data_.size() != 1)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const auto& prepared = constitutive.data_.values().front();
        if (!prepared.binds(reference.case_source, reference.beam,
                            reference.section_symmetry_policy, generations))
            throw ArithmeticStop{FailureCode::StaleGeneration};

        std::optional<CaseBeamInitialStateResidual> state_residual;
        const auto prepare_support = [&]() {
            if (state_accuracy == nullptr)
                return take(evaluate_case_beam_fixed_supports(source, owner, placement, generations,
                                                              clock, trial, current, clock_limits,
                                                              geometry, limits, plan));
            auto checked = take(qualify_case_beam_initial_state(
                source, owner, placement, generations, clock, trial, current, *state_accuracy,
                clock_limits, geometry, limits, plan));
            state_residual = checked.residual;
            return std::move(checked.constraints);
        };
        auto support = prepare_support();
        if (require_free_beam && !support.rows.values().empty())
            throw ArithmeticStop{FailureCode::Unsupported};
        Counter counter{limits.cancellation, limits.maximum_scalar_work, support.used_work};
        counter.charge();
        geometry.maximum_scalar_operations -= support.geometry_work.scalar_operations;
        geometry.maximum_partition_visits -= support.geometry_work.partition_visits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);

        const JetMath m(counter);
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        const auto nodes = current_nodes(placement, current, exact, m);
        auto result = CaseBeamInitialStructureResult{std::move(support),
                                                     generations,
                                                     reference.case_source,
                                                     reference.beam,
                                                     acceleration_direction,
                                                     {},
                                                     {},
                                                     {},
                                                     0,
                                                     std::nullopt,
                                                     state_residual,
                                                     std::nullopt};
        if (dense_scales != nullptr) {
            const auto rows = result.constraints.rows.size();
            if (dense_scales->constraint_acceleration.size() != rows)
                throw ArithmeticStop{FailureCode::InvalidInput};
            for (const auto& scale : dense_scales->acceleration)
                static_cast<void>(positive_initial_scale(scale, m.s));
            auto constraint_scales =
                take(plan.allocate<BeamMassInterval>(sd::partition_index(rows), operation));
            for (std::size_t i = 0; i < rows; ++i) {
                const auto& scale = dense_scales->constraint_acceleration[i];
                static_cast<void>(positive_initial_scale(scale, m.s));
                constraint_scales.values()[i] = scale;
            }
            result.dense_mass.emplace(CaseBeamInitialMassMatrix{
                {}, dense_scales->acceleration, std::move(constraint_scales)});
        }
        const auto stage = [&]() {
            if (!stationary_seed)
                return initial_direction(nodes, acceleration_direction, result.angular_acceleration,
                                         m);
            if (dense_scales)
                throw ArithmeticStop{FailureCode::InvalidInput};
            for (std::size_t i = 0; i < nodes.size(); ++i) {
                const auto& rate = current.ends[i];
                const auto& acceleration = acceleration_direction[i];
                const auto moving = [](const auto& x) {
                    return x.lower.sign() != 0 || x.upper.sign() != 0;
                };
                const auto driven = [](const auto& x) {
                    return x.lower.mantissa != 0 || x.upper.mantissa != 0;
                };
                if (std::ranges::any_of(rate.translation_metres_per_second, moving) ||
                    std::ranges::any_of(rate.spatial_rotation_radians_per_second, moving) ||
                    std::ranges::any_of(acceleration.world_metres_per_second_squared, driven) ||
                    std::ranges::any_of(acceleration.right_chart_radians_per_second_squared,
                                        driven))
                    throw ArithmeticStop{FailureCode::InvalidInput};
            }
            return apply_direction(nodes, {*stationary_seed, {}}, {}, m);
        }();
        const auto mass = projected_section(reference.section.spatial_inertia, limits, m.s);
        std::optional<PrescribedLoads> loads;
        if (reference.applicable_load_count != 0 || reference.has_case_masses)
            loads.emplace(qualify_loads(source, reference, result.constraints.time,
                                        clock.intervals.values()[current.time.interval],
                                        clock_limits.fields, exact, m.s));
        auto& buffers = workspace.data_.values().front();
        Polynomials polynomials{m,
                                {buffers.convolution, buffers.accumulator},
                                {buffers.work},
                                from_case(reference.material_length_metres, m.s)};
        const auto original =
            solve(stage, mass, polynomials, &prepared.law, loads ? &*loads : nullptr,
                  stationary_seed ? ElementDirection::Trial : ElementDirection::Acceleration);
        if (stationary_seed)
            result.stationary_tangent = original_rows(original.derivative);
        else
            result.mass_action = original_rows(original.derivative);
        result.residual_at_zero_acceleration = original_rows(original.force);
        if (result.dense_mass) {
            const auto matrix =
                assemble_mass_columns(stage, mass, polynomials, plan, loads ? &*loads : nullptr);
            auto coefficients = take(
                plan.allocate<BeamMassInterval>(sd::partition_index(matrix.size()), operation));
            std::ranges::transform(matrix, coefficients.values().begin(), from_grid);
            const auto acceleration_seed = acceleration_columns(acceleration_direction, m.s);
            for (std::size_t i = 0; i < original_beam_columns; ++i) {
                Interval action{};
                for (std::size_t j = 0; j < original_beam_columns; ++j)
                    action = m.s.add(action, m.s.product(matrix[i * original_beam_columns + j],
                                                         acceleration_seed[j]));
                if (action.low > original.derivative[i].high ||
                    action.high < original.derivative[i].low)
                    throw ArithmeticStop{FailureCode::PrecisionUnresolved};
            }
            result.dense_mass->row_major = std::move(coefficients);
        }
        counter.charge();
        result.used_work = counter.operations;
        const auto consumed = exact.info();
        geometry.maximum_scalar_operations -= consumed.scalar_operations;
        geometry.maximum_partition_visits -= consumed.partition_visits;
        return result;
    });
}

core::Result<CaseBeamInitialAccelerationBalance> CaseBeamInertiaNewton::recover_initial(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    const CaseBeamEndpointBalanceRequest& request, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan, const CaseBeamInitialStateAccuracy* state_accuracy) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInitialAccelerationBalance> {
        if (trial.target().parent.has_value() != (current.time.interval != 0))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        require_right_start(current.time);
        auto geometry = exact_limits;
        return recover_physical_balance(source, owner, constitutive, placement, generations, clock,
                                        trial, current, clock_limits, precision, geometry, limits,
                                        request, workspace, plan, state_accuracy);
    });
}

core::Result<CaseBeamFirstEndpointBalance> CaseBeamInertiaNewton::recover_first_endpoint(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& exact_limits, const CaseBeamMassLimits& limits,
    const CaseBeamEndpointBalanceRequest& request, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) const noexcept {
    return guarded([&]() -> core::Result<CaseBeamFirstEndpointBalance> {
        static_cast<void>(take(first_kinematics(trial)));
        const auto& data = data_.values().front();
        if (data.generations != generations || current.time.stamp != data.clock->stamp ||
            current.time.interval != data.clock->interval ||
            current.time.step != data.clock->step || current.time.side != data.clock->side)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        auto geometry = exact_limits;
        auto physical = take(recover_physical_balance(
            source, owner, constitutive, placement, generations, clock, trial, current,
            clock_limits, precision, geometry, limits, request, workspace, plan, nullptr, true));
        p1::Work work{physical.physical.interval_steps, request.maximum_interval_steps,
                      limits.cancellation};
        CaseBeamFirstEndpointBalance result{std::move(physical), {}, {}, {}, {}};
        for (std::size_t n = 0; n < result.algorithmic.size(); ++n)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                auto& algorithmic = result.algorithmic[n];
                auto& difference = result.physical_minus_algorithmic[n];
                const auto& recovered = result.physical.physical_world[n];
                algorithmic.translation_metres_per_second_squared[axis] =
                    from_grid(data.nodes[n].world_acceleration[axis][0]);
                algorithmic.spatial_rotation_radians_per_second_squared[axis] =
                    from_grid(data.nodes[n].world_angular_acceleration[axis][0]);
                difference.translation_metres_per_second_squared[axis] =
                    p1::subtract(recovered.translation_metres_per_second_squared[axis],
                                 algorithmic.translation_metres_per_second_squared[axis], work);
                difference.spatial_rotation_radians_per_second_squared[axis] = p1::subtract(
                    recovered.spatial_rotation_radians_per_second_squared[axis],
                    algorithmic.spatial_rotation_radians_per_second_squared[axis], work);
            }
        work.step();
        result.physical.physical.interval_steps = work.used;
        return result;
    });
}

core::Result<CaseBeamEndpointBalance> CaseBeamInertiaNewton::recover_endpoint(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    std::span<const CaseBeamAcceptedWorldVelocity> history, const CaseFlowClockLimits& clock_limits,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& exact_limits,
    const CaseBeamMassLimits& limits, const CaseBeamEndpointBalanceRequest& request,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamEndpointBalance> {
        auto algorithmic = take(evaluate_case_beam_bdf2(
            owner, clock, trial, current, history, {generations.reference, generations.precision},
            clock_limits, exact_limits, plan));
        auto geometry = exact_limits;
        geometry.maximum_scalar_operations -= algorithmic.work.scalar_operations;
        geometry.maximum_partition_visits -= algorithmic.work.partition_visits;
        auto recovered = take(recover_physical_balance(
            source, owner, constitutive, placement, generations, clock, trial, current,
            clock_limits, precision, geometry, limits, request, workspace, plan, nullptr, true));
        CaseBeamEndpointBalance result{std::move(recovered.supports),
                                       std::move(recovered.physical),
                                       std::move(algorithmic),
                                       std::move(recovered.original_residual_at_zero_acceleration),
                                       std::move(recovered.physical_world),
                                       {},
                                       std::move(recovered.support_force_newtons),
                                       {},
                                       {}};
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        const Math math(counter);
        p1::Work work{result.physical.interval_steps, request.maximum_interval_steps,
                      limits.cancellation};
        for (std::size_t end = 0; end < result.physical_world.size(); ++end)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& dt = result.algorithmic.ends[end];
                const auto& physical = result.physical_world[end];
                auto& difference = result.physical_minus_bdf2[end];
                difference.translation_metres_per_second_squared[axis] = p1::subtract(
                    physical.translation_metres_per_second_squared[axis],
                    from_grid(from_case(dt.translation_metres_per_second_squared[axis], math)),
                    work);
                difference.spatial_rotation_radians_per_second_squared[axis] =
                    p1::subtract(physical.spatial_rotation_radians_per_second_squared[axis],
                                 from_grid(from_case(
                                     dt.spatial_rotation_radians_per_second_squared[axis], math)),
                                 work);
            }
        work.step();
        result.physical.interval_steps = work.used;
        return result;
    });
}

core::Result<CaseBeamInitialAccelerationBalance> CaseBeamInertiaNewton::recover_physical_balance(
    const io::SiCase& source, const CaseBeamReference& owner,
    const CaseBeamConstitutiveReference& constitutive, const CaseBeamCurrentPlacement& placement,
    CaseBeamMassGenerations generations, const case_clock_detail::Grid& clock,
    const core::TrialState& trial, const CaseBeamProjectedWorldVelocity& current,
    const CaseFlowClockLimits& clock_limits, const sd::BeamLogPrecision& precision,
    structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    const CaseBeamEndpointBalanceRequest& request, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan, const CaseBeamInitialStateAccuracy* state_accuracy,
    bool fixed_endpoint) noexcept {
    return guarded([&]() -> core::Result<CaseBeamInitialAccelerationBalance> {
        namespace a = aero::detail;
        namespace en = enclosed_linear;
        constexpr auto n = original_beam_columns;
        const auto target = trial.target();
        const auto& context = request.scales.context;
        if (!trial.active() || context.trial != target.trial ||
            context.cache.fingerprint != target.model ||
            context.cache.model != target.model_generation ||
            context.cache.matrix != target.numerical_generation ||
            context.cache.chart != generations.chart ||
            context.cache.precision != generations.precision)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const bool admit_supports = state_accuracy != nullptr || fixed_endpoint;
        if (state_accuracy != nullptr && !std::holds_alternative<CaseBeamCaseTranslationRateScales>(
                                             state_accuracy->support_rate_scales))
            throw ArithmeticStop{FailureCode::InvalidInput};
        const auto order = request.scales.unknown.size();
        if (request.scales.residual.size() != order ||
            request.scales.unknown_units.size() != order ||
            request.scales.residual_units.size() != order || order < n || order - n > 6 ||
            (!admit_supports && order != n) ||
            !(request.original.original_absolute > 0. &&
              request.original.original_absolute <= case_beam_force_balance_fraction) ||
            request.original.original_relative != 0.)
            throw ArithmeticStop{FailureCode::InvalidInput};

        const auto& checked = take(source.source_case()).get();
        const auto root = take(checked.root());
        const auto mode = root.analysis.record();
        const auto* transient = std::get_if<schema::AnalysisTransient>(&mode);
        const auto model = root.model.record();
        using Physics = decltype(transient->physics.selected());
        if (transient == nullptr || transient->physics.selected() != Physics::ItemStructural ||
            model.joints.size() != 0 || model.masses.size() != 0 || model.beams.size() != 1 ||
            model.shells.size() != 0)
            throw ArithmeticStop{FailureCode::Unsupported};
        if (!io::detail::same_identity(take(checked.identity()), placement.source))
            throw ArithmeticStop{FailureCode::StaleGeneration};

        Counter scale_work{limits.cancellation, limits.maximum_scalar_work};
        const Math scale_math(scale_work);
        InitialScales scale;
        {
            sd::ReferenceArithmetic exact{geometry, plan};
            exact.admit();
            const auto scope = admit_supports ? InitialScaleScope::SupportedForceBalance
                                              : InitialScaleScope::ForceBalance;
            scale = initial_scales(source, root, placement.beam, exact, scale_math, scope);
            for (std::size_t i = 0; i < n; ++i) {
                // A rounded SI scale at or below the Case's lower bound cannot
                // make a failing physical row pass.
                const auto supplied =
                    to_grid(en::finite_word(request.scales.residual[i]), scale_math);
                if (supplied.low <= 0 || supplied.high > scale.force[i % 6].low)
                    throw ArithmeticStop{FailureCode::InvalidInput};
            }
            const auto consumed = exact.info();
            geometry.maximum_scalar_operations -= consumed.scalar_operations;
            geometry.maximum_partition_visits -= consumed.partition_visits;
        }
        std::array<BeamMassInterval, n> acceleration_scales;
        std::ranges::transform(request.scales.unknown.first(n), acceleration_scales.begin(),
                               en::finite_word);
        std::array<BeamMassInterval, 6> constraint_scales;
        const auto constraint_count = order - n;
        constexpr numerics::linear::UnitDimensions reaction_force{1, 1, -2, 0, 0, 0, 0};
        constexpr numerics::linear::UnitDimensions support_acceleration{1, 0, -2, 0, 0, 0, 0};
        for (std::size_t i = 0; i < constraint_count; ++i) {
            if (admit_supports && (request.scales.unknown_units[n + i] != reaction_force ||
                                   request.scales.residual_units[n + i] != support_acceleration))
                throw ArithmeticStop{FailureCode::InvalidInput};
            constraint_scales[i] = en::finite_word(request.scales.residual[n + i]);
        }
        const CaseBeamInitialDenseScales dense{
            acceleration_scales,
            std::span<const BeamMassInterval>{constraint_scales}.first(constraint_count)};
        auto assembly_limits = limits;
        assembly_limits.maximum_scalar_work -= scale_work.operations;
        auto assembly = take(evaluate_acceleration_balance(
            source, owner, constitutive, placement, generations, clock, trial, current, {},
            clock_limits, precision, geometry, assembly_limits, workspace, plan, &dense,
            state_accuracy, !admit_supports));
        Counter counter{limits.cancellation, limits.maximum_scalar_work,
                        scale_work.operations + assembly.used_work};
        p1::Work work{0, request.maximum_interval_steps, limits.cancellation};
        work.step();
        const JetMath m(counter);
        const auto supported = assembly.constraints.rows.values();
        if (supported.size() != constraint_count)
            throw ArithmeticStop{FailureCode::InvalidInput};
        if (!supported.empty()) {
            const auto step = from_case(clock.intervals.values()[current.time.interval].step, m.s);
            const auto step_squared = m.s.product(step, step);
            for (std::size_t i = 0; i < supported.size(); ++i) {
                const auto component = supported[i].component;
                if (component >= 3)
                    throw ArithmeticStop{FailureCode::Unsupported};
                if (fixed_endpoint && (!zero(to_grid(supported[i].position, m.s)) ||
                                       !zero(to_grid(supported[i].velocity, m.s)) ||
                                       !zero(to_grid(supported[i].acceleration_rhs, m.s))))
                    throw ArithmeticStop{FailureCode::LinearUnconverged};
                const auto reaction = to_grid(en::finite_word(request.scales.unknown[n + i]), m.s);
                const auto acceleration_limit =
                    m.s.quotient(scale.constraint[component], step_squared);
                const auto acceleration = to_grid(constraint_scales[i], m.s);
                if (reaction.low <= 0 || reaction.high > scale.reaction[component].low ||
                    acceleration.low <= 0 || acceleration.high > acceleration_limit.low)
                    throw ArithmeticStop{FailureCode::InvalidInput};
            }
        }
        a::LocalRootScratch rounding;
        // Bind the linear context's binary64 time to this exact declared clock.
        const auto time =
            a::enclose_p1_value(from_grid(from_case(assembly.constraints.time.seconds, m.s)),
                                core::Precision::Binary64, rounding);
        const auto time_word = std::get<a::SingleWord>(time.center()).value;
        if (context.time != std::scalbn(time_word, time.exponent()))
            throw ArithmeticStop{FailureCode::StaleGeneration};

        using Slot = std::optional<a::ScaledEnclosure>;
        const auto allocate = [&](std::size_t size) {
            return take(plan.allocate<Slot>(sd::partition_index(size), operation));
        };
        const auto pack = [&](const BeamMassInterval& interval) {
            work.step();
            return a::enclose_p1_value(interval, core::Precision::TwoWord, rounding);
        };
        auto mass = allocate(n * n), force = allocate(n);
        for (std::size_t i = 0; i < n; ++i) {
            const auto& force_row = assembly.residual_at_zero_acceleration[i / 6];
            const auto& component = i % 6 < 3 ? force_row.world_newtons[i % 6]
                                              : force_row.right_chart_newton_metres[i % 6 - 3];
            force.values()[i].emplace(pack(p1::negate(component, work)));
            for (std::size_t j = 0; j < n; ++j) {
                const auto index = i * n + j;
                mass.values()[index].emplace(pack(assembly.dense_mass->row_major.values()[index]));
            }
        }
        auto gradient = allocate(constraint_count * n);
        auto acceleration_rhs = allocate(constraint_count);
        for (std::size_t i = 0; i < constraint_count; ++i) {
            const auto& row = supported[i];
            acceleration_rhs.values()[i].emplace(pack(row.acceleration_rhs));
            for (std::size_t column = 0; column < n; ++column)
                gradient.values()[i * n + column].emplace(pack(row.chart_gradient[column]));
        }
        J1InitialRows system;
        system.layout = {n, 0, constraint_count};
        system.mass = mass.values();
        system.force = force.values();
        system.constraint = gradient.values();
        system.acceleration_rhs = acceleration_rhs.values();
        auto physical = take(solve_j1_endpoint_balance(
            system, request.scales, request.precision, request.algebraic, request.linear_limits,
            request.original, request.rhs, request.maximum_interval_steps - work.used, plan,
            limits.cancellation, request.refinement));
        work.used += physical.interval_steps;
        work.step();

        const auto& retained = physical.acceleration_and_multipliers.values().storage();
        const auto coefficient = [&](std::size_t row) {
            if (const auto* binary = std::get_if<numerics::Binary64<double>>(&retained))
                return en::finite_word(binary->values.values()[row]);
            if (const auto* pair = std::get_if<numerics::TwoWord<double>>(&retained))
                return en::word_enclosure(
                    a::DoubleWord{pair->hi.values()[row], pair->lo.values()[row]}, work);
            throw ArithmeticStop{FailureCode::PrecisionUnsupported};
        };
        std::array<CaseBeamAccelerationDirection, 2> chart;
        for (std::size_t end = 0; end < 2; ++end)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                chart[end].world_metres_per_second_squared[axis] = coefficient(6 * end + axis);
                chart[end].right_chart_radians_per_second_squared[axis] =
                    coefficient(6 * end + axis + 3);
            }
        std::array<CaseBeamInitialAngularAcceleration, 2> angular;
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        const auto nodes = current_nodes(placement, current, exact, m);
        static_cast<void>(initial_direction(nodes, chart, angular, m));
        CaseBeamInitialAccelerationBalance result{std::move(assembly.constraints),
                                                  std::move(physical),
                                                  std::move(assembly.residual_at_zero_acceleration),
                                                  std::move(chart),
                                                  {},
                                                  {},
                                                  assembly.qualified_state};
        const auto multipliers = result.physical.original_multipliers.values();
        for (std::size_t i = 0; i < multipliers.size(); ++i) {
            const auto& row = result.supports.rows.values()[i];
            const auto& words = multipliers[i];
            const auto multiplier = en::word_enclosure(a::DoubleWord{words[0], words[1]}, work);
            const auto end = static_cast<std::size_t>(row.endpoint);
            auto& reaction = result.support_force_newtons[end];
            for (std::size_t axis = 0; axis < reaction.size(); ++axis)
                reaction[axis] = p1::subtract(
                    reaction[axis],
                    p1::multiply(row.chart_gradient[6 * end + axis], multiplier, work), work);
        }
        for (std::size_t end = 0; end < result.physical_world.size(); ++end)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                auto& recovered = result.physical_world[end];
                recovered.translation_metres_per_second_squared[axis] =
                    result.physical_chart[end].world_metres_per_second_squared[axis];
                recovered.spatial_rotation_radians_per_second_squared[axis] = p1::add(
                    angular[end].world_bias[axis], angular[end].world_direction[axis], work);
            }
        const auto consumed = exact.info();
        geometry.maximum_scalar_operations -= consumed.scalar_operations;
        geometry.maximum_partition_visits -= consumed.partition_visits;
        work.step();
        result.physical.interval_steps = work.used;
        return result;
    });
}

core::Result<CaseBeamInertiaNewtonResult>
CaseBeamInertiaNewton::apply(const core::TrialState& trial, CaseBeamMassGenerations generations,
                             const CaseBeamInertiaDirection& action,
                             const CaseBeamMassLimits& limits,
                             CaseBeamInertiaWorkspace& workspace) const noexcept {
    auto result = apply_bound(trial, generations, nullptr, action, limits, workspace);
    if (!result)
        return std::unexpected(result.error());
    return CaseBeamInertiaNewtonResult{result->target, std::move(result->direction),
                                       result->used_work};
}

core::Result<CaseBeamSectionRecovery> CaseBeamInertiaNewton::recover_section(
    const CaseBeamReference& owner, const CaseBeamConstitutiveReference& constitutive,
    const CaseBeamStepTrial& step, CaseBeamMassGenerations generations,
    const CaseBeamSectionCut& cut, const sd::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& limits, const CaseBeamMassLimits& mass_limits,
    CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamSectionRecovery> {
        const auto& reference = take(owner.view()).get();
        const auto& placement = step.placement();
        if (!step.trial().active() || step.trial().target() != placement.target ||
            workspace.data_.size() != 1 || placement.generations != generations ||
            placement.beam != reference.beam || constitutive.data_.size() != 1 ||
            !constitutive.data_.values().front().binds(reference.case_source, reference.beam,
                                                       reference.section_symmetry_policy,
                                                       generations) ||
            placement.symmetry != reference.section_symmetry_policy ||
            !io::detail::same_identity(placement.source, reference.case_source))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        Counter counter{mass_limits.cancellation, mass_limits.maximum_scalar_work};
        counter.charge();
        auto geometry = limits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        if ((cut.normal != CaseBeamCutNormal::Increasing &&
             cut.normal != CaseBeamCutNormal::Decreasing) ||
            cut.fraction.sign() < 0 || exact.compare(cut.fraction, exact.constant("1")) > 0)
            throw ArithmeticStop{FailureCode::InvalidInput};
        const JetMath m(counter);
        const auto station = bounded_section_word(cut.fraction, mass_limits, m.s);
        const auto nodes = current_nodes(placement, step.velocity(), exact, m);
        const auto motion = beam_motion(apply_direction(nodes, {}, {}, m), m);
        auto& buffers = workspace.data_.values().front();
        Polynomials polynomials{m,
                                {buffers.convolution, buffers.accumulator},
                                {buffers.work},
                                from_case(reference.material_length_metres, m.s)};
        const auto response = section_response(constitutive.data_.values().front().law, motion,
                                               polynomials.material_length, m.s);
        const auto curve = pose(motion, polynomials);
        CaseBeamSectionRecovery result{placement.target, cut.normal, from_grid(station),
                                       cut.world_origin_metres};
        Rot frame{};
        Vector lever{};
        for (unsigned i = 0; i < 3; ++i) {
            const auto centre = m.s.add(from_case(placement.ends[0].origin_metres[i], m.s),
                                        at_point(curve.at(i, 3, 0), station, m.s));
            result.frame.world_metres[i] = from_grid(centre);
            lever[i][0] = m.s.subtract(centre, to_grid(cut.world_origin_metres[i], m.s));
            for (unsigned j = 0; j < 3; ++j) {
                frame[i][j][0] = at_point(curve.at(i, j, 0), station, m.s);
                result.frame.rotation[i * 3 + j] = from_grid(frame[i][j][0]);
            }
        }
        const auto sign = m.c(cut.normal == CaseBeamCutNormal::Increasing ? 1 : -1);
        const auto transfer = [&](const SectionVector& section, CaseBeamCutWrench& out) {
            Vector force{}, couple{};
            for (unsigned i = 0; i < 3; ++i) {
                force[i][0] = section[i];
                couple[i][0] = section[i + 3];
                out.material[i] = from_grid(section[i]);
                out.material[i + 3] = from_grid(section[i + 3]);
            }
            const auto world = m.act(sign, m.value(frame, force));
            const auto moment = m.plus(m.act(sign, m.value(frame, couple)), m.cross(lever, world));
            for (unsigned i = 0; i < 3; ++i) {
                out.world_newtons[i] = from_grid(world[i][0]);
                out.world_newton_metres[i] = from_grid(moment[i][0]);
            }
        };
        transfer(response.elastic, result.elastic);
        transfer(response.viscous, result.viscous);
        transfer(response.wrench, result.total);
        counter.charge();
        result.used_work = counter.operations;
        return result;
    });
}

core::Result<CaseBeamFrameResult> CaseBeamInertiaNewton::section_frame(
    const CaseBeamReference& owner, const CaseBeamStepTrial& step,
    CaseBeamMassGenerations generations, const CaseBeamFrameInput& input,
    const sd::BeamLogPrecision& precision, const structure::PgReferenceLimits& limits,
    const CaseBeamMassLimits& mass_limits, CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan) noexcept {
    return guarded([&]() -> core::Result<CaseBeamFrameResult> {
        const auto& reference = take(owner.view()).get();
        const auto& placement = step.placement();
        if (!step.trial().active() || step.trial().target() != placement.target ||
            workspace.data_.size() != 1 || placement.generations != generations ||
            placement.beam != reference.beam ||
            placement.symmetry != reference.section_symmetry_policy ||
            !io::detail::same_identity(placement.source, reference.case_source))
            throw ArithmeticStop{FailureCode::StaleGeneration};
        Counter counter{mass_limits.cancellation, mass_limits.maximum_scalar_work};
        counter.charge();
        auto geometry = limits;
        qualify_current_geometry(reference, placement, precision, geometry, plan);
        sd::ReferenceArithmetic exact{geometry, plan};
        exact.admit();
        const auto& yz = input.section_yz_metres;
        const auto& envelope = reference.section.envelope;
        if (input.fraction.sign() < 0 || exact.compare(input.fraction, exact.constant("1")) > 0 ||
            exact.compare(exact.abs(yz[0]), envelope[0]) > 0 ||
            exact.compare(exact.abs(yz[1]), envelope[1]) > 0 ||
            (reference.section_kind == CaseBeamSectionKind::Circle &&
             exact.compare(exact.add(exact.square(yz[0]), exact.square(yz[1])),
                           exact.square(envelope[0])) > 0))
            throw ArithmeticStop{FailureCode::InvalidInput};

        const JetMath m(counter);
        const auto station = bounded_section_word(input.fraction, mass_limits, m.s);
        const auto nodes = current_nodes(placement, step.velocity(), exact, m);
        const auto stage = apply_direction(nodes, {input.placement_direction, {}}, {}, m);
        auto& buffers = workspace.data_.values().front();
        Polynomials polynomials{m,
                                {buffers.convolution, buffers.accumulator},
                                {buffers.work},
                                from_case(reference.material_length_metres, m.s)};
        Vector eta{}, force{}, moment{}, shift{};
        for (unsigned i = 0; i < 3; ++i) {
            if (i != 0)
                eta[i] = constant(bounded_section_word(yz[i - 1], mass_limits, m.s));
            force[i] = constant(to_grid(input.world_newtons[i], m.s));
            moment[i] = constant(to_grid(input.body_newton_metres[i], m.s));
            shift[i] = constant(from_case(placement.ends[0].origin_metres[i], m.s));
        }
        CaseBeamFrameResult result{
            placement.target, {}, take(plan.allocate<CaseBeamFrameColumn>(12, operation))};
        constexpr std::array masks{0U, time_a, direction, time_a | direction};
        for (unsigned column = 0; column < 12; ++column) {
            const Rewind lifetime{polynomials.pool};
            const auto curve = pose(virtual_column(stage, column, m), polynomials);
            Rot frame{}, virtual_frame{};
            Vector point{}, virtual_point{};
            for (unsigned i = 0; i < 3; ++i)
                for (const auto mask : masks) {
                    point[i][mask] = at_point(curve.at(i, 3, mask), station, m.s);
                    for (unsigned j = 0; j < 3; ++j)
                        frame[i][j][mask] = at_point(curve.at(i, j, mask), station, m.s);
                }
            const auto offset = m.value(frame, eta);
            auto& out = result.columns.values()[column];
            for (unsigned i = 0; i < 3; ++i) {
                point[i] = m.add(shift[i], m.add(point[i], offset[i]));
                if (column == 0)
                    result.value.world_metres[i] = from_grid(point[i][0]);
                out.gradient.world_metres[i] = from_grid(point[i][time_a]);
                out.directional_gradient.world_metres[i] = from_grid(point[i][time_a | direction]);
                virtual_point[i][0] = point[i][time_a];
                virtual_point[i][direction] = point[i][time_a | direction];
                for (unsigned j = 0; j < 3; ++j) {
                    const auto& axis = frame[i][j];
                    const auto k = 3 * i + j;
                    if (column == 0)
                        result.value.rotation[k] = from_grid(axis[0]);
                    out.gradient.rotation[k] = from_grid(axis[time_a]);
                    out.directional_gradient.rotation[k] = from_grid(axis[time_a | direction]);
                    virtual_frame[i][j][0] = axis[time_a];
                    virtual_frame[i][j][direction] = axis[time_a | direction];
                }
            }
            const auto skew = m.product(transpose(frame), virtual_frame);
            Vector spin{};
            for (unsigned i = 0; i < 3; ++i) {
                const auto j = (i + 1) % 3, k = (i + 2) % 3;
                spin[i] = m.scale(m.sub(skew[k][j], skew[j][k]), 1, 2);
            }
            const auto load = m.add(m.dot(virtual_point, force), m.dot(spin, moment));
            out.generalized_load = from_grid(load[0]);
            out.directional_load = from_grid(load[direction]);
        }
        counter.charge();
        result.used_work = counter.operations;
        return result;
    });
}

core::Result<CaseBeamCenterlineMotion> CaseBeamInertiaNewton::centerline_motion(
    const core::TrialState& trial, CaseBeamMassGenerations generations,
    const structure::ExactRational& fraction, const CaseBeamMassLimits& limits,
    CaseBeamInertiaWorkspace& workspace, const CaseBeamPhysicalSample* physical) const noexcept {
    return guarded([&]() -> core::Result<CaseBeamCenterlineMotion> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        if (!trial.active() || data_.size() != 1 || workspace.data_.size() != 1)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const auto& data = data_.values().front();
        if (data.target != trial.target() || data.generations != generations || !data.clock)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const JetMath m(counter);
        const auto station = from_case(fraction, m.s);
        if (station.low < 0 || station.high > Math::grid())
            throw ArithmeticStop{FailureCode::InvalidInput};
        auto& buffers = workspace.data_.values().front();
        Polynomials polynomials{
            m, {buffers.convolution, buffers.accumulator}, {buffers.work}, data.material_length};
        // Evaluate the same bounded SE(3) exponential used for prescribed loads.
        auto stage = apply_direction(data.nodes, {}, data.bdf_slope, m);
        if (physical) {
            if (physical->target != data.target)
                throw ArithmeticStop{FailureCode::StaleGeneration};
            for (std::size_t n = 0; n < physical->world.size(); ++n) {
                const auto& a = physical->world[n];
                Vector alpha{};
                for (std::size_t k = 0; k < 3; ++k) {
                    stage.world_a[n][k][0] =
                        to_grid(a.translation_metres_per_second_squared[k], m.s);
                    alpha[k][0] = to_grid(a.spatial_rotation_radians_per_second_squared[k], m.s);
                }
                stage.body_alpha[n] = m.value(transpose(rotation(stage.orientation[n], m)), alpha);
            }
        }
        const auto curve = pose(beam_motion(stage, m), polynomials);
        // current_nodes removes a constant shift. The time jet retains
        // both absolute world velocities, including the first node's.
        CaseBeamCenterlineMotion point;
        for (unsigned axis = 0; axis < 3; ++axis) {
            point.offset_metres[axis] = from_grid(at_point(curve.at(axis, 3, 0), station, m.s));
            point.world_metres_per_second[axis] =
                from_grid(at_point(curve.at(axis, 3, time_a), station, m.s));
        }
        if (physical) {
            auto& acceleration = point.physical_metres_per_second_squared.emplace();
            for (unsigned axis = 0; axis < 3; ++axis)
                acceleration[axis] =
                    from_grid(at_point(curve.at(axis, 3, time_a | time_b), station, m.s));
        }
        return point;
    });
}

core::Result<CaseBeamStructuralAction> CaseBeamInertiaNewton::apply_structure(
    const core::TrialState& trial, CaseBeamMassGenerations generations,
    const CaseBeamConstitutiveReference& reference, const CaseBeamInertiaDirection& action,
    const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace) const noexcept {
    return apply_bound(trial, generations, &reference, action, limits, workspace);
}

core::Result<CaseBeamStructuralAction> CaseBeamInertiaNewton::apply_bound(
    const core::TrialState& trial, CaseBeamMassGenerations generations,
    const CaseBeamConstitutiveReference* reference, const CaseBeamInertiaDirection& action,
    const CaseBeamMassLimits& limits, CaseBeamInertiaWorkspace& workspace) const noexcept {
    return guarded([&]() -> core::Result<CaseBeamStructuralAction> {
        Counter counter{limits.cancellation, limits.maximum_scalar_work};
        counter.charge();
        if (!trial.active() || data_.size() != 1 || workspace.data_.size() != 1)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const auto& data = data_.values().front();
        const auto target = trial.target();
        if (data.target != target || data.generations != generations || !data.clock)
            throw ArithmeticStop{FailureCode::StaleGeneration};
        const ConstitutiveLaw* law = nullptr;
        if (reference != nullptr) {
            if (reference->data_.size() != 1)
                throw ArithmeticStop{FailureCode::StaleGeneration};
            const auto& prepared = reference->data_.values().front();
            if (!data.source ||
                !prepared.binds(*data.source, data.beam, data.symmetry, generations))
                throw ArithmeticStop{FailureCode::StaleGeneration};
            if (data.has_loads && !data.loads)
                throw ArithmeticStop{FailureCode::Unsupported};
            law = &prepared.law;
        }
        auto& buffers = workspace.data_.values().front();
        const JetMath m(counter);
        const auto stage = apply_direction(data.nodes, action, data.bdf_slope, m);
        Polynomials polynomials{
            m, {buffers.convolution, buffers.accumulator}, {buffers.work}, data.material_length};
        const auto rows = solve(stage, data.section, polynomials, law,
                                data.loads ? &*data.loads : nullptr, ElementDirection::Trial);
        CaseBeamStructuralAction result{target, *data.clock};
        result.direction = original_rows(rows.derivative);
        if (law != nullptr) {
            result.ends = original_rows(rows.force);
            result.stored_energy_joules = from_grid(rows.stored_energy);
            result.dissipated_power_watts = from_grid(rows.dissipated_power);
        }
        counter.charge();
        result.used_work = counter.operations;
        return result;
    });
}
} // namespace uvlas::coupling::detail
