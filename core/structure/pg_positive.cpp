#include "structure/pg_positive.hpp"

#include "numeric/owned_array.hpp"

namespace uvlas::structure::shell::plate_detail {
namespace {
using stiffness_detail::inspect;
using Z = PlateInteger;
struct Box {
    numeric::Array<Z> net;
    Z threshold;
};
struct Shape {
    Exponent degree{};
    std::array<Size, 3> stride{};
    Size count{1};
    template <class F>
    void lines(unsigned axis, Work& work, const F& visit) const {
        const Size step = stride[axis], width = step * (degree[axis] + 1);
        for (Size base = 0; base < count; base += width)
            for (Size offset = 0; offset < step; ++offset) {
                work.charge();
                visit(base + offset, step, degree[axis]);
            }
    }
};
Box allocate(Size count, Work& work) {
    storage<Box>(work, 1, 1);
    storage<Z>(work, count, 1);
    return {numeric::Array<Z>(count), 0};
}
// Horner on x=2t-1. Multiplication by x raises the Bernstein degree
// k-1 to k. Keep coefficients scaled by k! to avoid divisions.
void convert(Box& box, const Shape& s, Work& work) {
    for (unsigned a = 0; a < 3; ++a) {
        const unsigned n = s.degree[a];
        if (n == 0)
            continue;
        storage<Z>(work, n + 1, 1);
        numeric::Array<Z> row(n + 1);
        s.lines(a, work, [&](Size start, Size step, unsigned degree) {
            row[0] = box.net[start + degree * step];
            Z factor = 1;
            for (unsigned k = 1; k <= degree; ++k) {
                factor *= k;
                inspect(factor, work);
                const Z term = factor * box.net[start + (degree - k) * step];
                row[k] = 0;
                for (unsigned i = k; i > 0; --i) {
                    row[i] = term + i * row[i - 1] - (k - i) * row[i];
                    inspect(row[i], work);
                }
                row[0] = term - k * row[0];
                inspect(row[0], work);
            }
            for (unsigned i = 0; i <= degree; ++i)
                box.net[start + i * step] = row[i];
        });
        for (unsigned k = 1; k <= n; ++k)
            box.threshold *= k;
        inspect(box.threshold, work);
    }
}
// Bisect at t=1/2 by de Casteljau. Both children have the same
// additional denominator 2^degree, including the arithmetic error.
Box bisect(Box& left, const Shape& s, unsigned axis, Work& work) {
    Box right = allocate(s.count, work);
    const unsigned n = s.degree[axis];
    storage<Z>(work, n + 1, 1);
    numeric::Array<Z> row(n + 1);
    s.lines(axis, work, [&](Size start, Size step, unsigned degree) {
        for (unsigned i = 0; i <= degree; ++i)
            row[i] = left.net[start + i * step];
        for (unsigned i = 0; i <= degree; ++i) {
            auto& l = left.net[start + i * step];
            auto& r = right.net[start + (degree - i) * step];
            l = row[0] << (degree - i);
            r = row[degree - i] << (degree - i);
            inspect(l, work);
            inspect(r, work);
            for (unsigned j = 0; j < degree - i; ++j) {
                row[j] += row[j + 1];
                inspect(row[j], work);
            }
        }
    });
    left.threshold <<= n;
    inspect(left.threshold, work);
    right.threshold = left.threshold;
    return right;
}
unsigned varying_axis(const Box& b, const Shape& s, Work& work) {
    Z maximum = 0;
    unsigned axis = 0;
    for (unsigned a = 0; a < 3; ++a)
        s.lines(a, work, [&](Size start, Size step, unsigned degree) {
            for (unsigned i = 0; i < degree; ++i) {
                const Z v = abs(b.net[start + i * step] - b.net[start + (i + 1) * step]);
                inspect(v, work);
                if (v > maximum) {
                    maximum = v;
                    axis = a;
                }
            }
        });
    if (maximum == 0)
        throw Code::PrecisionUnresolved;
    return axis;
}
void certify(Box box, const Shape& s, unsigned& splits, Work& work) {
    convert(box, s, work);
    numeric::Array<Box> stack;
    stack.push_back(std::move(box));
    while (!stack.empty()) {
        Box b = std::move(stack.back());
        stack.pop_back();
        // Only endpoint coefficients are point values. A negative interior
        // coefficient by itself does not witness an inversion.
        for (unsigned mask = 0; mask < 8; ++mask) {
            Size index = 0;
            for (unsigned a = 0; a < 3; ++a)
                if ((mask & (1U << a)) != 0)
                    index += s.degree[a] * s.stride[a];
            work.charge();
            if (b.net[index] <= -b.threshold)
                throw Code::GeometryInvalid;
        }
        work.charge(s.count);
        if (std::ranges::all_of(b.net, [&](const Z& x) { return x > b.threshold; }))
            continue;
        if (splits == 0)
            throw Code::PrecisionUnresolved;
        --splits;
        const auto axis = varying_axis(b, s, work);
        stack.push_back(bisect(b, s, axis, work));
        stack.push_back(std::move(b));
    }
}
Z denominator_for(const std::map<Exponent, Z>&, const Q& error, Work&) {
    return denominator(error);
}
Z denominator_for(const std::map<Exponent, Q>& det, const Q& error, Work& work) {
    Z common = denominator(error);
    for (const auto& entry : det) {
        common = lcm(common, denominator(entry.second));
        inspect(common, work);
    }
    return common;
}
template <class T>
void check_sign(const std::map<Exponent, T>& det, const Q& error, unsigned& splits, Work& work) {
    work.check(error);
    if (error < 0)
        throw Code::InvalidInput;
    Shape s;
    T center = 0, tail = 0;
    for (const auto& [e, x] : det) {
        if constexpr (std::is_same_v<T, Z>)
            inspect(x, work);
        else
            work.check(x);
        if (x == 0)
            continue;
        for (unsigned a = 0; a < 3; ++a)
            s.degree[a] = std::max(s.degree[a], e[a]);
        if (e == Exponent{})
            center = x;
        else
            tail += abs(x);
    }
    if constexpr (std::is_same_v<T, Z>)
        inspect(tail, work);
    else
        work.check(tail);
    if (center <= -error)
        throw Code::GeometryInvalid;
    // Every Bernstein coefficient of a monomial on this cube is bounded
    // by one in magnitude (convex combinations of products of +/-1).
    if (center - tail > error)
        return;
    for (unsigned a = 0; a < 3; ++a) {
        s.stride[a] = s.count;
        const Size width = Size{s.degree[a]} + 1;
        if (width > work.cap.nonzeros / s.count || width > std::numeric_limits<unsigned>::max())
            throw Code::ResourceExceeded;
        s.count *= width;
    }
    Box box = allocate(s.count, work);
    const Z common = denominator_for(det, error, work);
    box.threshold = numerator(error) * (common / denominator(error));
    inspect(box.threshold, work);
    for (const auto& [e, x] : det) {
        if (x == 0)
            continue;
        auto& y = box.net[e[0] + s.stride[1] * e[1] + s.stride[2] * e[2]];
        if constexpr (std::is_same_v<T, Q>)
            y = numerator(x) * (common / denominator(x));
        else
            y = x * common;
        inspect(y, work);
    }
    certify(std::move(box), s, splits, work);
}
} // namespace
void certify_det(const std::map<Exponent, Q>& det, unsigned& splits, Work& work) {
    check_sign(det, Q(0), splits, work);
}
void certify_det(const std::map<Exponent, PlateInteger>& det, const Q& error, unsigned& splits,
                 Work& work) {
    check_sign(det, error, splits, work);
}
} // namespace uvlas::structure::shell::plate_detail
