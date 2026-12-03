#include "pg_flat_sparse_tangent.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas;
using namespace uvlas::structure;
using namespace uvlas::structure::detail;

template <class T>
T take(core::Result<T> result) {
    REQUIRE(result);
    return std::move(result).value();
}

TEST_CASE("Flat sparse original tangent combines overlapping triangles without losing entries",
          "[R-05][N4-05][negative]") {
    constexpr auto bytes = std::uint64_t{64} << 20;
    core::ResourcePlan memory{bytes};
    const PgReferenceLimits arithmetic{{256, 256, 256, 8, 8, 8192, 32768,
                                        ExactEstimateAdmission{bytes}, ExactTimingMode::Disabled},
                                       10000,
                                       1000,
                                       {}};
    auto rational = [&](std::string_view text) {
        return take(ExactRational::from_integer_pair(text, "1", arithmetic.algebra, memory));
    };

    const PgSparseChartIdentity chart{};
    auto tangent = take(PgFlatSparseTangent::prepare(chart, 2, 3, memory));
    const std::array first{PgFlatNativeStiffnessEntry{0, 0, rational("2")},
                           PgFlatNativeStiffnessEntry{0, 1, rational("1")},
                           PgFlatNativeStiffnessEntry{1, 1, rational("3")}};
    const std::array overlap{PgFlatNativeStiffnessEntry{0, 1, rational("-1")},
                             PgFlatNativeStiffnessEntry{1, 1, rational("4")}};
    const std::array second{PgFlatNativeStiffnessEntry{1, 2, rational("5")}};
    REQUIRE(tangent.append(0, 1, first, arithmetic, memory));
    REQUIRE(tangent.append(0, 1, overlap, arithmetic, memory));
    REQUIRE(tangent.append(1, 1, second, arithmetic, memory));
    REQUIRE(tangent.entries().size() == 3);
    CHECK(tangent.entries()[1].newtons_per_metre == rational("7"));
    CHECK(tangent.entries()[2].row == 4);
    CHECK(tangent.entries()[2].column == 5);

    // An append that would require a fourth entry must leave the old owner unchanged.
    const std::array excess{PgFlatNativeStiffnessEntry{0, 5, rational("9")}};
    const auto over = tangent.append(0, 2, excess, arithmetic, memory);
    REQUIRE_FALSE(over);
    CHECK(over.error().code == core::FailureCode::ResourceExceeded);
    const std::array unsorted{PgFlatNativeStiffnessEntry{1, 2, rational("3")},
                              PgFlatNativeStiffnessEntry{0, 2, rational("2")}};
    const auto invalid = tangent.append(0, 1, unsorted, arithmetic, memory);
    REQUIRE_FALSE(invalid);
    CHECK(invalid.error().code == core::FailureCode::InvalidInput);

    const std::array<PgCartesianExactPosition, 2> direction{{
        {rational("1"), rational("2"), rational("3")},
        {rational("4"), rational("5"), rational("6")},
    }};
    auto moved = std::move(tangent);
    // NOLINTBEGIN(bugprone-use-after-move): verify that moving leaves an inactive tangent.
    CHECK(tangent.entries().empty());
    const auto stale = tangent.apply({chart, direction}, arithmetic, memory);
    // NOLINTEND(bugprone-use-after-move)
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);

    const auto result = take(moved.apply({chart, direction}, arithmetic, memory));
    const std::array expected{"2", "14", "0", "0", "30", "25"};
    for (std::size_t i = 0; i < expected.size(); ++i)
        CHECK(result.values()[i / 3][i % 3] == rational(expected[i]));
}
} // namespace
