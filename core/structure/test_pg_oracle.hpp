#pragma once

#include "structure/pg_coefficients.hpp"

#include <stdexcept>

namespace pg_oracle {
using namespace uvlas::structure;
using Q = Rational;
using Poly = Coefficients;
inline void term(Poly& p, Power k, const Q& x) {
    p[k] += x;
    if (p[k] == 0)
        p.erase(k);
}
inline Poly sum(Poly a, const Poly& b, const Q& factor = 1) {
    for (const auto& [key, x] : b)
        term(a, key, factor * x);
    return a;
}
inline Poly mul(const Poly& a, const Poly& b, const Q& factor = 1) {
    Poly p;
    for (const auto& [i, x] : a)
        for (const auto& [j, y] : b)
            term(p, {i.first + j.first, i.second + j.second}, factor * x * y);
    return p;
}
inline const Poly& unit_poly() {
    static const Poly unit{{{0, 0}, 1}};
    return unit;
}

inline Q power(const Q& x, unsigned n) {
    Q q = 1;
    for (unsigned i = 0; i < n; ++i)
        q *= x;
    return q;
}
inline unsigned binomial(unsigned a, unsigned b) {
    unsigned v = 1;
    for (unsigned i = 1; i <= b; ++i)
        v = v * (a + 1 - i) / i;
    return v;
}
inline Power key(bool t, unsigned degree) {
    return t ? Power{0, degree} : Power{degree, 0};
}
// Affine power (center+scale*u)^m expanded in closed form.
inline Poly affine(bool t, const Q& center, const Q& scale, unsigned m) {
    Poly value;
    for (unsigned i = 0; i <= m; ++i)
        term(value, key(t, i), binomial(m, i) * power(center, m - i) * power(scale, i));
    return value;
}
inline Poly coordinate(bool t, unsigned n, unsigned c, unsigned m) {
    return affine(t, Q(2 * c + 1, 4 * n), Q(1, 4 * n), m);
}

inline Poly partial(const Poly& p, bool t, unsigned n) {
    Poly result;
    for (const auto& [k, x] : p) {
        const unsigned degree = t ? k.second : k.first;
        if (degree)
            term(result, {k.first - (t ? 0U : 1U), k.second - (t ? 1U : 0U)}, 4 * n * degree * x);
    }
    return result;
}
inline Poly dy(const Poly& p, const PgGraph& g) {
    return sum(partial(p, true, g.n), partial(p, false, g.n), -g.sweep / g.width);
}
inline Poly dx(const Poly& p, const PgGraph& g) {
    return mul(unit_poly(), partial(p, false, g.n), Q(1) / g.width);
}
inline void equal(const Poly& actual, const Poly& expected) {
    if (actual != expected)
        throw std::runtime_error("exact coefficient mismatch");
}

} // namespace pg_oracle
