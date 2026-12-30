#pragma once
#include "numeric/mass_mac.hpp"

#include <utility>
namespace uvlas::numeric::mass_detail {
using Q = boost::multiprecision::cpp_rational;
struct Work {
    const std::stop_token& stop;
    std::uint64_t remaining;
    void charge(std::uint64_t amount = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (amount > remaining)
            throw Code::ResourceExceeded;
        remaining -= amount;
    }
};
struct Products {
    Work& work;
    std::size_t columns;
    std::uint64_t bits;
    void check(const Q& x) const {
        if (boost::multiprecision::msb(denominator(x)) >= bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= bits))
            throw Code::ResourceExceeded;
    }
    void validate(std::span<const MassField> previous, std::span<const MassField> current) const {
        for (auto side : {previous, current})
            for (const auto& mode : side)
                for (auto field : {mode.real, mode.imag, mode.mass_real, mode.mass_imag}) {
                    if (field.size() != columns)
                        throw Code::InvalidInput;
                    for (const auto& row : field) {
                        work.charge();
                        for (const auto& v : row)
                            check(v);
                    }
                }
    }
    std::pair<Q, Q> dot(const MassField& a, const MassField& b) const {
        Q x{}, y{};
        for (std::size_t k = 0; k < columns; ++k)
            for (unsigned j = 0; j < 3; ++j) {
                work.charge();
                const auto& ar = a.real[k][j];
                const auto& ai = a.imag[k][j];
                const auto& br = b.mass_real[k][j];
                const auto& bi = b.mass_imag[k][j];
                x += ar * br + ai * bi;
                y += ar * bi - ai * br;
                check(x);
                check(y);
            }
        return std::pair{std::move(x), std::move(y)};
    }
};
} // namespace uvlas::numeric::mass_detail
