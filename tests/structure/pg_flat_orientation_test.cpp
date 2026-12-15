#include "pg_flat_orientation.hpp"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <limits>
#include <string>
#include <vector>

namespace {
using namespace uvlas;
using namespace uvlas::structure;
using namespace uvlas::structure::detail;

struct ScalarTerm {
    unsigned u, v, depth;
    ExactRational coefficient;
};

struct OrientationFixture {
    static constexpr std::uint64_t bytes = 128ULL << 20U;
    core::ResourcePlan memory{bytes};
    PgReferenceLimits limits{{256, 256, 256, 8, 8, 8192, 32768, ExactEstimateAdmission{bytes},
                              ExactTimingMode::Disabled},
                             10'000'000,
                             10'000,
                             {}};

    ExactRational q(std::string_view numerator, std::string_view denominator = "1") {
        auto value =
            ExactRational::from_integer_pair(numerator, denominator, limits.algebra, memory);
        REQUIRE(value);
        return std::move(*value);
    }

    auto certify_scalar(std::span<const ScalarTerm> scalar, std::uint64_t subdivisions,
                        const PgReferenceLimits& work, core::ResourcePlan& plan,
                        bool all_directions = false) {
        std::vector<PgFlatGradientTerm> gradient;
        gradient.reserve(scalar.size());
        for (const auto& term : scalar) {
            const auto copy = [&] {
                auto cloned = term.coefficient.clone(limits.algebra, memory);
                REQUIRE(cloned);
                return std::move(cloned).value();
            };
            PgFlatGradientTerm entry{term.u, term.v, term.depth, {}};
            const bool constant = term.u == 0 && term.v == 0 && term.depth == 0;
            entry.tensor[4] = copy();
            if (all_directions || constant) {
                entry.tensor[0] = all_directions ? copy() : q("1");
                entry.tensor[8] = all_directions ? copy() : q("1");
            }
            gradient.push_back(std::move(entry));
        }
        return certify_pg_flat_orientation(gradient, subdivisions, work, plan);
    }

    auto bowl(ExactRational constant) {
        // Exact det F of X=u, Y=integral of p(u,t,depth) from 0 to v, Z=depth.
        // p is sum of squares around (1/3,1/3,1/7), plus a signed offset.
        return std::array{ScalarTerm{0, 0, 0, std::move(constant)},
                          ScalarTerm{0, 1, 0, q("-2", "3")},
                          ScalarTerm{1, 0, 0, q("-2", "3")},
                          ScalarTerm{0, 2, 0, q("1")},
                          ScalarTerm{2, 0, 0, q("1")},
                          ScalarTerm{0, 0, 1, q("-2", "7")},
                          ScalarTerm{0, 0, 2, q("1")}};
    }
};

void check_failure(const core::Result<PgFlatOrientationCertificate>& result,
                   core::FailureCode code) {
    CHECK_FALSE(result);
    if (!result) {
        CHECK(result.error().code == code);
        CHECK(result.error().operation == core::Operation::EvaluateStructure);
    }
}

TEST_CASE("Flat PG orientation covers the volume between sampled points", "[R-05][negative]") {
    OrientationFixture fixture;
    const auto positive = fixture.bowl(fixture.q("1753529", "7225344"));
    const auto negative = fixture.bowl(fixture.q("1752647", "7225344"));
    const auto zero = fixture.bowl(fixture.q("107", "441"));

    check_failure(fixture.certify_scalar(positive, 0, fixture.limits, fixture.memory),
                  core::FailureCode::PrecisionUnresolved);
    const auto certified = fixture.certify_scalar(positive, 400, fixture.limits, fixture.memory);
    INFO((certified ? -1 : static_cast<int>(certified.error().code)));
    REQUIRE(certified);
    if (certified)
        CHECK(certified->subdivisions == 246);
    const auto generous = fixture.certify_scalar(
        positive, std::numeric_limits<std::uint64_t>::max(), fixture.limits, fixture.memory);
    REQUIRE(generous);
    CHECK(generous.value().subdivisions == 246);
    // The negative pocket has exact minimum -1/16384 but all 405 eighth-grid
    // points are positive (smallest 26951/7225344). Exact zero is off the
    // dyadic subdivision grid and must not be accepted as strictly positive.
    check_failure(fixture.certify_scalar(negative, 400, fixture.limits, fixture.memory),
                  core::FailureCode::GeometryInvalid);
    check_failure(fixture.certify_scalar(zero, 200, fixture.limits, fixture.memory),
                  core::FailureCode::PrecisionUnresolved);
}

TEST_CASE("Flat PG orientation keeps exact degrees and boundary signs", "[R-05][negative]") {
    OrientationFixture fixture;
    const std::array maximal{ScalarTerm{0, 0, 0, fixture.q("1")},
                             ScalarTerm{4, 5, 2, fixture.q("1")}};
    const auto certified = fixture.certify_scalar(maximal, 0, fixture.limits, fixture.memory, true);
    INFO((certified ? -1 : static_cast<int>(certified.error().code)));
    REQUIRE(certified);
    if (certified)
        CHECK(certified->subdivisions == 0);

    const std::array outer_failure{ScalarTerm{0, 0, 0, fixture.q("1")},
                                   ScalarTerm{0, 0, 1, fixture.q("-1")}};
    check_failure(fixture.certify_scalar(outer_failure, 0, fixture.limits, fixture.memory),
                  core::FailureCode::GeometryInvalid);
    check_failure(fixture.certify_scalar({}, 0, fixture.limits, fixture.memory),
                  core::FailureCode::GeometryInvalid);

    const std::array excess{ScalarTerm{4, 6, 0, fixture.q("1")}};
    check_failure(fixture.certify_scalar(excess, 0, fixture.limits, fixture.memory),
                  core::FailureCode::InvalidInput);
    const std::array duplicate{ScalarTerm{0, 0, 0, fixture.q("1")},
                               ScalarTerm{0, 0, 0, fixture.q("1")}};
    check_failure(fixture.certify_scalar(duplicate, 0, fixture.limits, fixture.memory),
                  core::FailureCode::InvalidInput);

    core::ResourcePlan no_memory{0};
    check_failure(fixture.certify_scalar(maximal, 0, fixture.limits, no_memory),
                  core::FailureCode::ResourceExceeded);
    auto limited = fixture.limits;
    limited.maximum_scalar_operations = 0;
    check_failure(fixture.certify_scalar(maximal, 0, limited, fixture.memory),
                  core::FailureCode::ResourceExceeded);

    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    limited = fixture.limits;
    limited.cancellation = stop.get_token();
    check_failure(fixture.certify_scalar(maximal, 0, limited, fixture.memory),
                  core::FailureCode::Cancelled);
    REQUIRE(fixture.certify_scalar(maximal, 0, fixture.limits, fixture.memory, true));
}
TEST_CASE("Mixed PG polynomials and Cartesian determinant products preserve orientation",
          "[R-05][negative]") {
    OrientationFixture fixture;
    // The sum of five squares vanishes at (1/4,3/8,5/8), including the uv
    // and u*depth squares. The exact minima are + or - 1/1024.
    auto mixed = [&](std::string_view constant) {
        return std::array{ScalarTerm{0, 0, 0, fixture.q(constant, "1024")},
                          ScalarTerm{0, 1, 0, fixture.q("-3", "4")},
                          ScalarTerm{1, 0, 0, fixture.q("-1", "2")},
                          ScalarTerm{0, 2, 0, fixture.q("1")},
                          ScalarTerm{1, 1, 0, fixture.q("-3", "16")},
                          ScalarTerm{2, 0, 0, fixture.q("1")},
                          ScalarTerm{2, 2, 0, fixture.q("1")},
                          ScalarTerm{0, 0, 1, fixture.q("-5", "4")},
                          ScalarTerm{1, 0, 1, fixture.q("-5", "16")},
                          ScalarTerm{0, 0, 2, fixture.q("1")},
                          ScalarTerm{2, 0, 2, fixture.q("1")}};
    };
    const auto positive = mixed("643");
    const auto negative = mixed("641");
    check_failure(fixture.certify_scalar(positive, 0, fixture.limits, fixture.memory),
                  core::FailureCode::PrecisionUnresolved);

    // All nine entries are populated. F = P diag(1,p,1) Q for
    // P=[[1,2,0],[0,1,3],[1,2,1]] and Q=[[1,0,1],[2,1,2],[0,3,1]].
    // det(P)=det(Q)=1, so higher-order terms must cancel exactly.
    auto run = [&](const auto& p) {
        const std::array<int, 9> constant{1, 0, 1, 0, 9, 3, 1, 3, 2};
        const std::array<int, 9> multiplier{4, 2, 4, 2, 1, 2, 4, 2, 4};
        std::array<PgFlatGradientTerm, 11> matrix;
        for (std::size_t i = 0; i < p.size(); ++i) {
            const auto& term = p[i];
            matrix[i].u = term.u;
            matrix[i].v = term.v;
            matrix[i].depth = term.depth;
            for (std::size_t entry = 0; entry < constant.size(); ++entry) {
                const auto scale = fixture.q(std::to_string(multiplier[entry]));
                auto scaled =
                    term.coefficient.multiply(scale, fixture.limits.algebra, fixture.memory);
                REQUIRE(scaled);
                if (i == 0) {
                    const auto shift = fixture.q(std::to_string(constant[entry]));
                    auto translated =
                        scaled.value().add(shift, fixture.limits.algebra, fixture.memory);
                    REQUIRE(translated);
                    scaled = std::move(translated);
                }
                matrix[i].tensor[entry] = std::move(scaled).value();
            }
        }
        return certify_pg_flat_orientation(matrix, 100, fixture.limits, fixture.memory);
    };
    const auto proof = run(positive);
    INFO((proof ? -1 : static_cast<int>(proof.error().code)));
    REQUIRE(proof);
    CHECK(proof.value().subdivisions == 60);
    check_failure(run(negative), core::FailureCode::GeometryInvalid);
}
TEST_CASE("Near-identity Bernstein determinant bounds retain the entire volume",
          "[R-05][V-PG][negative]") {
    OrientationFixture fixture;
    const auto matrix = [&](std::string_view denominator) {
        std::array<PgFlatGradientTerm, 2> gradient{};
        for (const auto i : {0U, 4U, 8U})
            gradient.front().tensor[i] = fixture.q("1");
        auto& perturbation = gradient.back();
        perturbation.u = 9;
        perturbation.depth = 2;
        perturbation.tensor[1] = fixture.q("1", denominator);
        perturbation.tensor[5] = fixture.q("1", denominator);
        perturbation.tensor[6] = fixture.q("-1", denominator);
        return gradient;
    };

    // This cyclic perturbation has det F = 1 - (u^9 z^2 / 4)^3 >= 63/64.
    // The compact certificate fits this budget without expanding the determinant.
    auto compact = fixture.limits;
    compact.maximum_scalar_operations = 500;
    const auto proof = certify_pg_flat_orientation(matrix("4"), 0, compact, fixture.memory);
    REQUIRE(proof);
    CHECK(proof->subdivisions == 0);

    // The same field with unit amplitude has zero determinant at u=z=1.
    // The fast bound must send it to the exact Bernstein boundary check.
    check_failure(certify_pg_flat_orientation(matrix("1"), 0, fixture.limits, fixture.memory),
                  core::FailureCode::GeometryInvalid);
}

TEST_CASE("Bernstein gradient bounds include cancellation in all three variables",
          "[R-05][V-PG][negative]") {
    OrientationFixture fixture;
    // Expand (1-u-v)^9 by repeated multiplication, independently of the
    // product's binomial formula. p=(1-u-v)^9 (1-2z)^2 / 4 is in [0,1/4].
    std::array<std::array<int, 10>, 10> coefficients{};
    coefficients[0][0] = 1;
    for (unsigned step = 0; step < 9; ++step) {
        auto next = coefficients;
        for (unsigned u = 0; u <= step; ++u)
            for (unsigned v = 0; v <= step - u; ++v) {
                next[u + 1][v] -= coefficients[u][v];
                next[u][v + 1] -= coefficients[u][v];
            }
        coefficients = next;
    }
    constexpr std::array depth_weights{1, -4, 4};
    std::vector<PgFlatGradientTerm> gradient;
    for (unsigned z = 0; z < 3; ++z)
        for (unsigned total = 0; total <= 9; ++total)
            for (unsigned u = 0; u <= total; ++u) {
                const auto v = total - u;
                const auto numerator = coefficients[u][v] * depth_weights[z];
                auto& term = gradient.emplace_back(PgFlatGradientTerm{u, v, z, {}});
                term.tensor[1] = fixture.q(std::to_string(numerator), "4");
                term.tensor[5] = fixture.q(std::to_string(numerator), "4");
                term.tensor[6] = fixture.q(std::to_string(-numerator), "4");
            }
    for (const auto i : {0U, 4U, 8U})
        gradient.front().tensor[i] = fixture.q("1");
    // det F = 1 - p^3 >= 63/64. A full determinant array exceeds this plan.
    core::ResourcePlan compact{64U << 10U};
    const auto proof = certify_pg_flat_orientation(gradient, 0, fixture.limits, compact);
    REQUIRE(proof);
    CHECK(proof->subdivisions == 0);
    // Make the matrix upper triangular. Its last diagonal entry
    // 1-u^9 z^2 vanishes at u=z=1, v=0.
    for (auto& term : gradient)
        term.tensor[6] = {};
    gradient.back().tensor[8] = fixture.q("-1");
    fixture.limits.algebra.maximum_work_bits = 8192;
    fixture.limits.algebra.maximum_value_bits = 2048;
    check_failure(certify_pg_flat_orientation(gradient, 0, fixture.limits, fixture.memory),
                  core::FailureCode::GeometryInvalid);
}

} // namespace
