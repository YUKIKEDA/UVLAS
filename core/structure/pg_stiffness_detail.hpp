#pragma once
#include "structure/pg_plate_detail.hpp"
#include "structure/pg_stiffness.hpp"

namespace uvlas::structure::shell::stiffness_detail {
using namespace plate_detail;
using Z = PlateInteger;
struct Weight {
    unsigned column;
    Z value;
};
struct Gradient {
    unsigned axis{}, power{};
    std::array<Z, 3> shift; // deformation at zero free position
    std::vector<Weight> weights;
};
using Cell = std::vector<Gradient>;
struct Data {
    PgTraceId id{};
    unsigned n{}, bits{}, determinant_splits{};
    Z den, lambda, mu, material, common;
    Q volume, gradient_max;
    std::vector<Cell> cells;
    std::vector<Exponent> powers, pairs;
    std::vector<unsigned> sums;
    std::vector<std::vector<Weight>> moments;
    [[nodiscard]] unsigned pair(unsigned i, unsigned j) const {
        return sums[i * powers.size() + j];
    }
};
inline void inspect(const Z& x, Work& w) {
    w.charge();
    if (x != 0 && boost::multiprecision::msb(abs(x)) >= w.cap.integer_bits)
        throw Code::ResourceExceeded;
}
inline Exponent plus(const Exponent& a, const Exponent& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
} // namespace uvlas::structure::shell::stiffness_detail
