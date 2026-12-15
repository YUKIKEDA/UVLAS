#pragma once

#include "coupling/case_beam_weld.hpp"
#include "coupling/enclosed_linear_private.hpp"
#include "numerics/eigen_generalized_two_word.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <cmath>
#include <fstream>
#include <numbers>
#include <type_traits>
#include <vector>

namespace uvlas::test::fixed_free {
namespace a = aero::detail;
namespace p = a::p1;
namespace en = coupling::detail::enclosed_linear;
namespace eig = numerics::eigen::detail;
using coupling::detail::CaseBeamWeldRest;

template <class T>
T checked(core::Result<T> value) {
    if (!value)
        FAIL("Fixed-free beam verification failed with " << static_cast<int>(value.error().code));
    return std::move(*value);
}

struct PencilMatrix {
    numerics::PrecisionBuffer<double> center;
    std::vector<double> errors;
};

// Only the local-element fixture identifies the right endpoint with the left of
// e+1. Remove all six components at node 0. No connection is inferred from frames.
template <class T>
inline PencilMatrix assemble(std::span<const T> local, std::size_t elements,
                             std::span<const std::size_t> components, core::ResourcePlan& plan) {
    const auto width = components.size();
    const auto n = elements * width;
    const auto order = static_cast<core::Index>(n);
    auto high = checked(
        numerics::DenseReal::zeroed({order, order, order}, plan, core::Operation::ExtractEigen));
    auto low = checked(
        numerics::DenseReal::zeroed({order, order, order}, plan, core::Operation::ExtractEigen));
    std::vector<double> errors(n);
    p::Work work{0, 1'000'000, {}};
    a::LocalRootScratch scratch;
    for (std::size_t i = 0; i < n; ++i) {
        auto error = p::integer(0);
        const auto u = components[i % width];
        const auto row = i / width;
        for (std::size_t j = 0; j < n; ++j) {
            const auto v = components[j % width];
            const auto col = j / width;
            p::Interval entry{};
            if constexpr (std::is_same_v<std::remove_cv_t<T>, CaseBeamWeldRest::Block>) {
                if (row > col + 1 || col > row + 1)
                    continue;
                // Only restrict the product's assembled blocks to the free
                // modal family. Node zero remains available for reactions.
                const auto block = 3 * (1 + std::min(row, col)) + (row == col  ? 0U
                                                                   : row < col ? 1U
                                                                               : 2U);
                entry = local[block][6 * u + v];
            } else {
                if (row == col) {
                    entry = local[12 * (6 + u) + 6 + v];
                    if (row + 1 < elements)
                        entry = p::add(entry, local[12 * u + v], work);
                } else if (row == col + 1) {
                    entry = local[12 * (6 + u) + v];
                } else if (col == row + 1) {
                    entry = local[12 * u + 6 + v];
                } else {
                    continue;
                }
            }
            const auto scaled = a::enclose_p1_value(entry, core::Precision::TwoWord, scratch);
            auto pair = std::get<a::DoubleWord>(scaled.center());
            pair.high = std::scalbn(pair.high, scaled.exponent());
            pair.low = std::scalbn(pair.low, scaled.exponent());
            high.values()[i * n + j] = pair.high;
            low.values()[i * n + j] = pair.low;
            const auto delta = p::subtract(entry, en::word_enclosure(pair, work), work);
            error = p::add(error, p::absolute(delta), work);
        }
        errors[i] = en::outward_word(error.upper);
    }
    return {checked(numerics::PrecisionBuffer<double>::two_word(std::move(high), std::move(low),
                                                                core::NumericalGeneration{1})),
            std::move(errors)};
}

inline void verify(const auto& local, std::size_t elements) {
    std::ifstream input(UVLAS_BEAM_MODAL_RECORD);
    REQUIRE(input.good());
    const auto record = nlohmann::json::parse(input);
    REQUIRE(record.at("passed").get<bool>());
    nlohmann::json modes;
    for (const auto& row : record.at("records")) {
        if (row.at("case").get_ref<const nlohmann::json::string_t&>() ==
            "consistent_modes_vs_analytic_and_continuum") {
            REQUIRE(modes.is_null());
            modes = row;
        }
    }
    REQUIRE(modes.at("cases").size() == 9);
    const auto family = [&](std::string_view name, std::span<const std::size_t> components,
                            double wave_speed) {
        CAPTURE(elements, name);
        nlohmann::json reference;
        for (const auto& item : modes.at("cases"))
            if (item.at("type").get_ref<const nlohmann::json::string_t&>() == name &&
                item.at("n").get<std::size_t>() == elements) {
                REQUIRE(reference.is_null());
                reference = item.at("frequency_errors");
            }
        REQUIRE(reference.size() == (name == "bending" ? 2 : 3));
        // Check discarded directions on every retained block, including the clamp.
        for (const auto values : {local.stiffness.values(), local.mass.values()}) {
            const auto check = [&](std::span<const p::Interval> block, std::size_t width) {
                for (std::size_t row = 0; row < width; ++row)
                    for (std::size_t col = 0; col < width; ++col) {
                        if (std::ranges::find(components, row % 6) == components.end() ||
                            std::ranges::find(components, col % 6) != components.end())
                            continue;
                        CHECK(en::outward_word(p::absolute(block[width * row + col]).upper) <=
                              1e-12);
                    }
            };
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(local)>, CaseBeamWeldRest>) {
                for (const auto& block : values)
                    check(block, 6);
            } else
                check(values, 12);
        }
        core::ResourcePlan plan{1U << 26U};
        const auto k = assemble(local.stiffness.values(), elements, components, plan);
        const auto m = assemble(local.mass.values(), elements, components, plan);
        const eig::TwoWordMatrixEnclosure stiffness{k.center, k.errors};
        const eig::TwoWordMatrixEnclosure mass{m.center, m.errors};
        const numerics::linear::EstimateAdmission memory{1U << 24U};
        const std::vector<double> scales(elements * components.size(), 1.);
        static_cast<void>(checked(eig::qualify_two_word_original_mass(mass, memory, plan)));
        const auto solution = checked(eig::generalized_two_word_candidate(
            k.center, m.center, scales, 1., core::NumericalGeneration{2}, memory, plan));
        const auto bounds = checked(
            eig::bound_two_word_generalized(stiffness, mass, solution, scales, 1., 1., {}, plan));
        CAPTURE(bounds.residual, bounds.orthogonality, bounds.normalization);
        CHECK(bounds.residual <= 1e-10);
        CHECK(bounds.orthogonality <= 1e-8);
        CHECK(bounds.normalization <= 1e-8);
        const auto& eigenvalues =
            std::get<numerics::TwoWord<double>>(solution.eigenvalues.storage());
        REQUIRE(eigenvalues.hi.values().size() == scales.size());
        for (std::size_t i = 0; i < reference.size(); ++i) {
            const auto exact = name == "bending"
                                   ? modes.at("bending_reference").at(i).get<double>()
                                   : (static_cast<double>(i) + 0.5) * std::numbers::pi * wave_speed;
            const auto omega = std::sqrt(eigenvalues.hi.values()[i] + eigenvalues.lo.values()[i]);
            const auto relative = std::abs(omega - exact) / exact;
            CAPTURE(i, omega, exact, relative);
            CHECK(std::abs(relative - reference.at(i).get<double>()) <= 1e-8);
            if (elements >= (name == "bending" ? 64U : 32U))
                CHECK(relative <= 0.004);
        }
    };
    // Independent Saint-Venant rectangular torsion series, using the first 201 odd terms.
    double odd_sum = 0.;
    for (int k = 1; k <= 401; k += 2)
        odd_sum += std::tanh(k * std::numbers::pi * 100.) / std::pow(k, 5);
    const auto torsion =
        0.2 * 1e-9 / 3 * (1 - 192 * 0.005 * odd_sum / std::pow(std::numbers::pi, 5));
    const auto rotary = 2.3 * 0.0002 * (0.2 * 0.2 + 0.001 * 0.001) / 12;
    family("axial", std::array<std::size_t, 1>{0}, std::sqrt(1e6 / 2.3));
    family("torsion", std::array<std::size_t, 1>{3}, std::sqrt((1e6 / 2.6) * torsion / rotary));
    family("bending", std::array<std::size_t, 2>{1, 5}, 0.);
}
} // namespace uvlas::test::fixed_free
