#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_plate_action.hpp"

#include <memory>

namespace uvlas::structure::shell {
namespace stiffness_detail {
struct Data;
}
using PlateInteger = numeric::ExactInteger;
struct PlateSystem {
    unsigned order{};
    // Packed upper columns K_ij at j*(j+1)/2+i; Cartesian-interleaved
    // free coordinates. Multiply force and tangent integers by the same scale.
    numeric::Array<PlateInteger> force, tangent;
    Rational scale, energy;
    Rational force_error, tangent_error, energy_error; // absolute, per entry
    std::uint64_t actions{}, bytes{};
};
class PlateStiffness {
public:
    // One bounded rectangular patch, with the same flat homogeneous material
    // and zero initial strain as plate_action. The state is absolute.
    [[nodiscard]] static numeric::Result<PlateStiffness>
    prepare(const PlateTrial&, unsigned bits, PlateLimits,
            const std::stop_token& stop = {}) noexcept;
    // Original Cartesian rows for reaction recovery before chart reduction.
    // The input must carry the original equation ID and the lifted position.
    [[nodiscard]] static numeric::Result<PlateStiffness>
    original(const PlateTrial&, unsigned bits, PlateLimits,
             const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] numeric::Result<PlateSystem>
    assemble(PgChartInput, PgTraceLimits, const std::stop_token& stop = {}) const noexcept;

private:
    static numeric::Result<PlateStiffness> build(const PlateTrial&, unsigned, PlateLimits, bool,
                                                 const std::stop_token&) noexcept;
    friend class PlateIntegration;
    explicit PlateStiffness(std::shared_ptr<const stiffness_detail::Data> p)
        : data_(std::move(p)) {}
    std::shared_ptr<const stiffness_detail::Data> data_;
};
} // namespace uvlas::structure::shell
