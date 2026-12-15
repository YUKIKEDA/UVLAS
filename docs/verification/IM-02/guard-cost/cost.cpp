#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <source_location>
#include <stdexcept>
#include <variant>

namespace {
namespace mp = boost::multiprecision;
struct Traffic {
    std::size_t bytes{}, requests{}, live{}, peak{};
};
Traffic traffic;
void require(bool ok, std::source_location at = std::source_location::current()) {
    if (!ok)
        throw std::runtime_error("witness mismatch at line " + std::to_string(at.line()));
}
template <class T>
struct Counter : std::allocator<T> {
    T* allocate(std::size_t n) {
        auto* p = std::allocator<T>::allocate(n);
        auto bytes = n * sizeof(T);
        traffic.bytes += bytes;
        ++traffic.requests;
        traffic.live += bytes;
        traffic.peak = std::max(traffic.peak, traffic.live);
        return p;
    }
    void deallocate(T* p, std::size_t n) {
        traffic.live -= n * sizeof(T);
        std::allocator<T>::deallocate(p, n);
    }
};
using Integer =
    mp::cpp_int_backend<0, 0, mp::signed_magnitude, mp::unchecked, Counter<mp::limb_type>>;
using Q = mp::number<mp::rational_adaptor<Integer>, mp::et_off>;
constexpr double inf = std::numeric_limits<double>::infinity();
double up(double x) {
    return std::nextafter(x, inf);
}
double down(double x) {
    return std::nextafter(x, -inf);
}
struct Box {
    double lo{}, hi{};
    Box() = default;
    explicit Box(double x) : lo(x), hi(x) {}
    Box(double a, double b) : lo(a), hi(b) {
        if (!std::isfinite(a) || !std::isfinite(b) || a > b)
            throw std::overflow_error("invalid interval");
    }
    friend Box operator+(Box a, Box b) {
        return {down(a.lo + b.lo), up(a.hi + b.hi)};
    }
    friend Box operator*(Box a, Box b) {
        const auto [l, h] = std::minmax({a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi});
        return {down(l), up(h)};
    }
};
template <class T>
using Input = std::array<T, 10>;
template <class T>
using Output = std::array<T, 6>;
template <class T>
Output<T> material(const Input<T>& f) {
    const T zero{0}, minus{-1}, young{200000000000LL}, half{0.5};
    std::array<T, 3> s{}, d{};
    for (std::size_t i = 0; i < 3; ++i) {
        const T v = f[i] * f[1] + f[3 + i] * f[4] + f[6 + i] * f[7];
        s[i] = (v + (i == 1 ? minus : zero)) * young * half;
        d[i] = (f[3 + i] * half + (i == 1 ? f[4] * half : zero)) * young * half;
    }
    Output<T> out;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto dot = [&](const auto& x) -> T {
            return f[3 * i] * x[0] + f[3 * i + 1] * x[1] + f[3 * i + 2] * x[2];
        };
        out[i] = dot(s) * f[9] * half;
        out[i + 3] = (dot(d) + (i == 1 ? half * s[1] : zero)) * f[9] * half;
    }
    return out;
}

using Limits = std::array<double, 2>;
Limits bound(const Input<double>& f, const Output<double>& y) {
    Input<Box> ranges;
    for (std::size_t i = 0; i < f.size(); ++i)
        ranges[i] = Box(down(f[i]), up(f[i]));
    const auto z = material(ranges);
    Limits r{};
    for (std::size_t i = 0; i < 6; ++i) {
        if (!std::isfinite(y[i]))
            return {inf, inf};
        r[i / 3] =
            std::max(r[i / 3], up(std::max(std::abs(y[i] - z[i].lo), std::abs(y[i] - z[i].hi))));
    }
    return r;
}
using Result = std::variant<Output<double>, Output<Q>>;
Result choose(const Input<Q>& exact, const Input<double>& f, Limits budget) {
    try {
        auto y = material(f);
        const auto r = bound(f, y);
        if (std::isfinite(budget[0]) && std::isfinite(budget[1]) && r[0] <= budget[0] &&
            r[1] <= budget[1])
            return y;
    } catch (const std::overflow_error&) {
    }
    return material(exact);
}

double cpu() {
    timespec t{};
    require(clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t) == 0);
    return double(t.tv_sec) * 1e9 + double(t.tv_nsec);
}
template <class F>
void sample(int state, int round, const char* path, int n, F fn) {
    const auto start = traffic;
    traffic.peak = start.live;
    const auto t = cpu();
    for (int i = 0; i < n; ++i) {
        asm volatile("" ::: "memory");
        auto result = fn();
        asm volatile("" : : "m"(result) : "memory");
    }
    const auto elapsed = cpu() - t;
    const auto stop = traffic;
    require(stop.live == start.live);
    std::cout << state << ',' << round << ',' << path << ',' << n << ',' << elapsed / n << ','
              << (stop.bytes - start.bytes) / n << ',' << (stop.requests - start.requests) / n
              << ',' << stop.peak - start.live << '\n';
}
void run(int state) {
    Input<Q> exact;
    Input<double> f;
    Output<Q> witness;
    for (auto& x : exact)
        std::cin >> x;
    for (auto& x : f)
        std::cin >> x;
    for (auto& x : witness)
        std::cin >> x;
    Limits expected;
    std::cin >> expected[0] >> expected[1];
    require(bool(std::cin));
    for (std::size_t i = 0; i < 10; ++i)
        require(Q(down(f[i])) <= exact[i] && exact[i] <= Q(up(f[i])));
    const auto y = material(f);
    const auto r = bound(f, y);
    require(r == expected);
    require(material(exact) == witness);
    for (std::size_t i = 0; i < 6; ++i)
        require(abs(Q(y[i]) - witness[i]) <= Q(r[i / 3]));
    require(choose(exact, f, r) == Result(y));
    for (std::size_t i = 0; i < 2; ++i) {
        auto b = r;
        b[i] = down(r[i]);
        require(choose(exact, f, b) == Result(witness));
        b[i] = up(r[i]);
        require(choose(exact, f, b) == Result(y));
    }
    for (double v :
         {inf, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::max()}) {
        auto broken = f;
        broken[0] = v;
        require(choose(exact, broken, r) == Result(witness));
    }
    require(choose(exact, f, {0, 0}) == Result(witness));
    const int n = state == 0 ? 100 : 2;
    for (int j = 0; j < 7; ++j) {
        sample(state, j, "fp64", 100000, [&] { return material(f); });
        sample(state, j, "guard", 1000, [&] { return choose(exact, f, r); });
        sample(state, j, "exact", n, [&] { return material(exact); });
        sample(state, j, "retry", n, [&] { return choose(exact, f, {0, 0}); });
    }
}
} // namespace
int main() {
    std::cout << std::setprecision(15)
              << "state,round,path,n,cpu_ns,limb_bytes,requests,peak_limb_bytes\n";
    run(0);
    run(1);
    require(traffic.live == 0);
}
