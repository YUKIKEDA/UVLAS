#pragma once

#include "coupling/case_beam_weld.hpp"
#include "coupling/enclosed_linear_private.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <vector>

namespace uvlas::test::beam_tip {
namespace p = aero::detail::p1;
using I = p::Interval;
using coupling::detail::CaseBeamWeldRest;

// Recover a square strain factor from the two coupling entries per
// element. Solve its transpose, then the kinematic equations, retaining
// interval displacements until the full original row check.
inline double verify(const CaseBeamWeldRest& source, std::size_t count,
                     std::int64_t inverse_height) {
    p::Work work{0, 1000000, {}};
    const auto add = [&](const I& x, const I& y) { return p::add(x, y, work); };
    const auto sub = [&](const I& x, const I& y) { return p::subtract(x, y, work); };
    const auto mul = [&](const I& x, const I& y) { return p::multiply(x, y, work); };
    const auto div = [&](const I& x, const I& y) { return p::divide(x, y, work); };
    const auto upper = [](const auto& x) {
        return coupling::detail::enclosed_linear::outward_word(x.upper);
    };
    const auto one = p::integer(1);
    const auto length = div(one, p::integer(static_cast<std::int64_t>(count)));
    const auto half = p::scale(length, -1);
    const auto height = div(one, p::integer(inverse_height));
    const auto area = div(height, p::integer(5));
    const auto young = p::integer(1000000);
    const auto bending = div(mul(mul(young, area), mul(height, height)), p::integer(12));
    const auto shear = div(mul(p::integer(25), mul(young, area)), p::integer(78));
    const auto load = div(bending, p::integer(1000000));
    const auto exact = add(div(load, mul(p::integer(3), bending)), div(load, shear));
    const auto blocks = source.stiffness.values();
    struct Element {
        I a, b, shear_dual, bending_dual;
    };
    std::vector<Element> rows(count);
    I right_shear{}, right_moment{};
    for (std::size_t j = count; j > 0; --j) {
        auto& e = rows[j - 1];
        const auto& coupling_block = blocks[3 * (j - 1) + 1];
        const auto a2 = sub({}, coupling_block[7]);
        const auto b2 = sub(mul(mul(half, half), a2), coupling_block[35]);
        REQUIRE(p::compare(a2.lower, {}) > 0);
        REQUIRE(p::compare(b2.lower, {}) > 0);
        e.a = p::square_root(a2, work);
        e.b = p::square_root(b2, work);
        const auto force = j == count ? load : right_shear;
        e.shear_dual = div(force, e.a);
        e.bending_dual = div(add(right_moment, mul(half, add(force, right_shear))), e.b);
        right_shear = mul(e.a, e.shear_dual);
        right_moment = mul(e.b, e.bending_dual);
    }
    std::vector<std::array<I, 6>> state(count + 1);
    for (std::size_t j = 1; j <= count; ++j) {
        const auto& e = rows[j - 1];
        const auto& prev = state[j - 1];
        auto& next = state[j];
        next[5] = add(prev[5], div(e.bending_dual, e.b));
        next[1] = add(prev[1], add(div(e.shear_dual, e.a), mul(half, add(prev[5], next[5]))));
    }
    const auto tolerance = div(one, p::integer(100000000));
    I worst{};
    for (std::size_t j = 0; j <= count; ++j) {
        for (std::size_t i = 0; i < 6; ++i) {
            I value{};
            for (std::size_t k = (j == 0 ? 0 : j - 1); k <= std::min(j + 1, count); ++k) {
                const auto block = 3 * std::min(j, k) + (j == k ? 0U : j < k ? 1U : 2U);
                for (std::size_t dof = 0; dof < 6; ++dof)
                    value = add(value, mul(blocks[block][6 * i + dof], state[k][dof]));
            }
            I expected{};
            if (j == count && i == 1)
                expected = load;
            if (j == 0 && (i == 1 || i == 5))
                expected = sub({}, load);
            const auto error = div(p::absolute(sub(value, expected)), load);
            if (p::compare(error.upper, worst.upper) > 0)
                worst = error;
        }
    }
    const auto relative = upper(div(p::absolute(sub(state.back()[1], exact)), exact));
    const auto residual = upper(worst);
    const auto tip = upper(state.back()[1]);
    CAPTURE(count, inverse_height, tip, residual, relative);
    CHECK(p::compare(worst.upper, tolerance.lower) <= 0);
    std::ifstream input(UVLAS_BEAM_MODAL_RECORD);
    REQUIRE(input.good());
    const auto records = nlohmann::json::parse(input);
    REQUIRE(records.at("passed").get<bool>());
    std::size_t matches{};
    for (const auto& record : records.at("records")) {
        if (record.at("case") != "Timoshenko_tip_force_convergence")
            continue;
        for (const auto& row : record.at("cases")) {
            if (row.at("n").get<std::size_t>() != count ||
                row.at("h").get<double>() != 1. / static_cast<double>(inverse_height))
                continue;
            ++matches;
            CHECK(std::abs(row.at("error").get<double>() - relative) < 1.e-8);
            CHECK(std::abs(row.at("tip").get<double>() - tip) / upper(exact) < 1.e-8);
            CHECK(row.at("residual").get<double>() <= 1.e-8);
        }
    }
    REQUIRE(matches == 1);
    return relative;
}
} // namespace uvlas::test::beam_tip
