#pragma once

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <numbers>

namespace uvlas::test::beam_section {
// Interior five-point Dirichlet operator on 2n by n equal cells.
// Diagonalize in the sine basis. An odd mode sums to cot(k*pi/(2*n))
// along an axis with n cells, and an even mode sums to zero.
inline double torsion_constant(int n) {
    const auto spacing = 0.1 / static_cast<double>(n);
    const auto angle = std::numbers::pi / (2 * n);
    double sum{};
    for (int j = 1; j < n; j += 2) {
        const auto y = j * angle;
        for (int i = 1; i < 2 * n; i += 2) {
            const auto x = i * angle / 2;
            const auto weight = 1 / (std::tan(x) * std::tan(y));
            const auto lambda =
                4 * (std::sin(x) * std::sin(x) + std::sin(y) * std::sin(y)) / (spacing * spacing);
            sum += weight * weight / lambda;
        }
    }
    return 16 * spacing * spacing * sum / (2 * n * n);
}

inline void verify_torsion(double delivered) {
    std::ifstream input(UVLAS_BEAM_MODAL_RECORD);
    REQUIRE(input.good());
    const auto record = nlohmann::json::parse(input);
    REQUIRE(record.at("passed").get<bool>());
    nlohmann::json poisson;
    for (const auto& row : record.at("records")) {
        if (row.at("case") == "Saint_Venant_torsion_vs_2D_Poisson") {
            REQUIRE(poisson.is_null());
            poisson = row;
        }
    }
    const auto& cases = poisson.at("cases");
    constexpr std::array cells{32, 64, 128};
    REQUIRE(cases.size() == cells.size());
    const auto series = poisson.at("series_J").get<double>();
    REQUIRE(series > 0.);
    CAPTURE(delivered, series);
    REQUIRE(std::abs(delivered - series) / series < 1e-10);
    auto previous = 1.;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const auto n = cells[i];
        const auto& row = cases.at(i);
        REQUIRE(row.at("N").get<int>() == n);
        const auto numerical = torsion_constant(n);
        const auto relative = std::abs(numerical - delivered) / delivered;
        CAPTURE(n, numerical, relative);
        CHECK(std::abs(numerical - row.at("J").get<double>()) / series < 1e-10);
        CHECK(std::abs(relative - row.at("relative_error").get<double>()) < 1e-10);
        CHECK(relative <= previous);
        previous = relative;
    }
    CHECK(previous <= .01);
    constexpr auto polar = .1 * .2 * (.1 * .1 + .2 * .2) / 12;
    const auto defect = std::abs(polar - delivered) / delivered;
    CHECK(defect > .1);
    CHECK(std::abs(defect - poisson.at("polar_substitution_defect").get<double>()) < 1e-10);
}
} // namespace uvlas::test::beam_section
