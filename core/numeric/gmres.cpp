#include "numeric/gmres.hpp"

#include "numeric/precision.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace uvlas::numeric {
namespace {
using V = KrylovVector;
double checked(double x) {
    if (!std::isfinite(x))
        throw Failure(Code::Nonfinite, "gmres.value");
    return x;
}
double norm(const V& x) {
    double s = 0;
    for (double a : x)
        s = std::hypot(s, a);
    return checked(s);
}
double dot(const V& a, const V& b) {
    double sum = 0, tail = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double p = a[i] * b[i], t = sum + p;
        tail += std::abs(sum) >= std::abs(p) ? (sum - t) + p : (p - t) + sum;
        sum = t;
    }
    return checked(sum + tail);
}
void add(V& a, double alpha, const V& b) {
    for (std::size_t i = 0; i < a.size(); ++i)
        a[i] = checked(a[i] + alpha * b[i]);
}
void rotate(double& a, double& b, double c, double s) {
    const double x = a;
    a = checked(c * x + s * b);
    b = checked(c * b - s * x);
}
} // namespace
Result<Correction> gmres(const KrylovOperator& op, std::span<const double> scale, double tol,
                         KrylovBudget budget, const std::stop_token& stop) noexcept try {
    const auto n = scale.size();
    if (!n || !budget.restart || !std::isfinite(tol) || tol <= 0 || tol >= 1)
        throw Failure(Code::InvalidInput, "gmres.parameters");
    const auto check_stop = [&]() {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "gmres.cancel");
    };
    check_stop();
    for (double v : scale)
        if (!std::isfinite(v) || v <= 0)
            throw Failure(Code::InvalidInput, "gmres.scale");
    const auto m = std::min<std::size_t>(budget.restart, n);
    // Two bases, Hessenberg, rotations and live scratch including candidate.
    const auto slots = budget.bytes / sizeof(double);
    if (n > slots / (2 * m + 13) || m + 1 > (slots - n * (2 * m + 13)) / (m + 5))
        throw Failure(Code::ResourceExceeded, "gmres.storage");
    Correction out{};
    out.value.resize(n);
    out.low.resize(n);
    auto call = [&](auto method, const V& x, bool count, auto... extra) {
        check_stop();
        if (count) {
            if (out.actions >= budget.actions)
                throw Failure(Code::ResourceExceeded, "gmres.actions");
            ++out.actions;
        }
        auto r = (op.*method)(x, extra..., stop);
        if (!r)
            throw r.error();
        check_stop();
        if (r->size() != n)
            throw Failure(Code::InvalidInput, "gmres.order");
        for (double value : *r)
            checked(value);
        return std::move(*r);
    };
    auto certify = [&]() {
        out.residual =
            call(&KrylovOperator::residual, out.value, true, std::span<const double>(out.low));
        out.maximum_scaled = 0;
        for (std::size_t i = 0; i < n; ++i)
            out.maximum_scaled =
                std::max(out.maximum_scaled, checked(std::abs(out.residual[i]) / scale[i]));
        return out.maximum_scaled <= tol;
    };
    if (certify())
        return out;
    std::vector<V> v(m + 1, V(n)), z(m);
    V h((m + 1) * m), c(m), s(m), rhs(m + 1), y(m);
    auto H = [&](std::size_t i, std::size_t j) -> double& { return h[j * (m + 1) + i]; };
    const double target = tol * *std::min_element(scale.begin(), scale.end());
    while (out.actions < budget.actions) {
        ++out.cycles;
        std::fill(rhs.begin(), rhs.end(), 0.);
        rhs[0] = norm(out.residual);
        for (std::size_t i = 0; i < n; ++i)
            v[0][i] = out.residual[i] / rhs[0];
        for (std::size_t j = 0; j < m; ++j) {
            if (budget.actions - out.actions < 2)
                throw Failure(Code::ResourceExceeded, "gmres.actions");
            z[j] = call(&KrylovOperator::precondition, v[j], false);
            auto w = call(&KrylovOperator::apply, z[j], true);
            for (std::size_t i = 0; i <= j; ++i)
                H(i, j) = 0;
            for (unsigned pass = 0; pass < 2; ++pass) {
                check_stop();
                for (std::size_t i = 0; i <= j; ++i) {
                    const double a = dot(v[i], w);
                    H(i, j) = checked(H(i, j) + a);
                    add(w, -a, v[i]);
                }
            }
            const auto beta = norm(w);
            H(j + 1, j) = beta;
            for (std::size_t i = 0; i < j; ++i)
                rotate(H(i, j), H(i + 1, j), c[i], s[i]);
            const double d = checked(std::hypot(H(j, j), beta));
            if (d == 0)
                throw Failure(Code::LinearUnconverged, "gmres.breakdown");
            c[j] = H(j, j) / d;
            s[j] = beta / d;
            H(j, j) = d;
            rotate(rhs[j], rhs[j + 1], c[j], s[j]);
            if (beta != 0 && j + 1 < m && budget.actions - out.actions > 1 &&
                std::abs(rhs[j + 1]) > target) {
                for (std::size_t i = 0; i < n; ++i)
                    v[j + 1][i] = w[i] / beta;
                continue;
            }
            for (std::size_t k = j + 1; k-- > 0;) {
                double b = rhs[k];
                for (std::size_t i = k + 1; i <= j; ++i)
                    b -= H(k, i) * y[i];
                y[k] = checked(b / H(k, k));
            }
            for (std::size_t k = 0; k <= j; ++k)
                for (std::size_t i = 0; i < n; ++i) {
                    const auto product = two_product(y[k], z[k][i]);
                    if (!product)
                        throw product.error();
                    const auto sum = two_sum(out.value[i], product->hi);
                    if (!sum)
                        throw sum.error();
                    const auto pair = two_sum(sum->hi, out.low[i] + (sum->lo + product->lo));
                    if (!pair)
                        throw pair.error();
                    out.value[i] = pair->hi;
                    out.low[i] = pair->lo;
                }
            if (certify())
                return out;
            break;
        }
    }
    throw Failure(Code::ResourceExceeded, "gmres.actions");
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "gmres.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::LinearUnconverged, "gmres.operator"));
}
} // namespace uvlas::numeric
