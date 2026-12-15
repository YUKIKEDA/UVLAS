#include "pg_flat_column_scratch.hpp"
#include "pg_flat_projection.hpp"
#include "pg_flat_sparse_tangent.hpp"
#include "pg_partition_test_support.hpp"
#include "pg_reference_arithmetic.hpp"

#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <stop_token>

namespace {
using namespace uvlas;
using namespace uvlas::structure;
using namespace uvlas::structure::detail;

template <class T>
T take(core::Result<T> result) {
    REQUIRE(result);
    return std::move(result).value();
}

TEST_CASE("Reduced flat tangent rounds signed coefficients at both sides of a binary midpoint",
          "[R-05][N4-05][verification][negative]") {
    using Z = boost::multiprecision::cpp_int;
    core::ResourcePlan memory{partition_test::cap};
    auto algebra = partition_test::exact_limits();
    algebra.maximum_work_bits = 65536;
    algebra.maximum_value_bits = 16384;
    const PgReferenceLimits limits{algebra, 1000000, 10000, {}};
    ReferenceArithmetic math{limits, memory};
    math.admit();
    const auto check = [&](const Z& numerator, const Z& denominator, double expected) {
        const auto exact = take(ExactRational::from_integer_pair(numerator.str(), denominator.str(),
                                                                 limits.algebra, memory));
        const auto result = pg_flat_round_word(math, exact);
        CHECK(std::bit_cast<std::uint64_t>(result) == std::bit_cast<std::uint64_t>(expected));
        const PgProjectionComparator reference{math, {}, 0};
        const auto full = pg_round_word(reference, exact);
        CHECK(std::bit_cast<std::uint64_t>(result) == std::bit_cast<std::uint64_t>(full));
    };
    const Z scale = Z{1} << 53;
    for (const int sign : {-1, 1}) {
        check(sign * (scale + 1), scale, sign * 1.0);
        check(sign * (scale + 3), scale, sign * 0x1.0000000000002p0);
        check(sign * (2 * scale - 1), scale, sign * 2.0);
        check(sign, Z{1} << 1075, sign * 0.0);
        check(sign * 3, Z{1} << 1075, sign * 0x1p-1073);
        check(sign, Z{1} << 1021, sign * 0x1p-1021);
        check(sign * (Z{1} << 1022), 1, sign * 0x1p1022);
        for (const unsigned shift : {64U, 1024U, 7200U, 8084U, 8085U, 16276U, 16277U}) {
            CAPTURE(sign, shift);
            const Z denominator = scale << shift;
            const Z middle = (scale + 1) << shift;
            check(sign * (middle - 1), denominator, sign * 1.0);
            check(sign * (middle + 1), denominator, sign * 0x1.0000000000001p0);
        }
    }
    check(0, 1, 0.);
}

TEST_CASE("Private binary64 projection storage survives exponent and sign changes",
          "[R-05][N4-05][verification][negative]") {
    constexpr auto bytes = std::uint64_t{64} << 20;
    const PgReferenceLimits limits{{256, 256, 256, 8, 8, 16384, 65536,
                                    ExactEstimateAdmission{bytes}, ExactTimingMode::Disabled},
                                   1000,
                                   1000,
                                   {}};
    core::ResourcePlan memory{sizeof(RationalStorage)};
    ReferenceArithmetic math{limits, memory};
    math.admit();
    ExactRational scratch;
    using Z = boost::multiprecision::cpp_int;
    const auto check = [&](double word, const Z& n, const Z& d) {
        scratch = reference_binary64(math, word, &scratch);
        const auto& value = ExactFactory::value(scratch);
        CHECK(boost::multiprecision::numerator(value) == n);
        CHECK(boost::multiprecision::denominator(value) == d);
        ExactFactory::retire(scratch);
    };
    check(-0.75, -3, 4);
    check(0x1p-1074, 1, Z{1} << 1074);
    check(-0x1p1023, -(Z{1} << 1023), 1);
    check(0.125, 1, 8);
    const auto rejected = ExactFactory::binary64(std::numeric_limits<double>::infinity(),
                                                 math.leaf_limits, memory, &scratch);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().code == core::FailureCode::Nonfinite);
    check(-0.0, 0, 1);
    CHECK(memory.allocated_bytes() == sizeof(RationalStorage));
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
    core::ResourcePlan no_storage{0};
    auto tangent = take(PgFlatSparseTangent::prepare(chart, 2, 3, no_storage));
    CHECK(no_storage.allocated_bytes() == 0);
    const std::array first{PgFlatNativeStiffnessEntry{0, 0, rational("2")},
                           PgFlatNativeStiffnessEntry{0, 1, rational("1")},
                           PgFlatNativeStiffnessEntry{1, 1, rational("3")}};
    const std::array overlap{PgFlatNativeStiffnessEntry{0, 1, rational("-1")},
                             PgFlatNativeStiffnessEntry{1, 1, rational("4")}};
    const std::array second{PgFlatNativeStiffnessEntry{1, 2, rational("5")}};
    const auto no_space = tangent.append(0, 1, first, arithmetic, no_storage);
    REQUIRE_FALSE(no_space);
    CHECK(no_space.error().code == core::FailureCode::ResourceExceeded);
    CHECK(tangent.entries().empty());
    const auto radius = rational("2");
    REQUIRE(tangent.append(0, 1, first, arithmetic, memory, radius));
    REQUIRE(tangent.append(0, 1, overlap, arithmetic, memory));
    REQUIRE(tangent.append(1, 1, second, arithmetic, memory));
    REQUIRE(tangent.entries().size() == 3);
    CHECK(tangent.entries()[1].newtons_per_metre == rational("7"));
    CHECK(tangent.entries()[2].row == 4);
    CHECK(tangent.entries()[2].column == 5);

    // An append that would require a fourth entry must leave the old owner unchanged.
    const std::array excess{PgFlatNativeStiffnessEntry{0, 5, rational("9")}};
    const auto over = tangent.append(0, 2, excess, arithmetic, memory, radius);
    REQUIRE_FALSE(over);
    CHECK(over.error().code == core::FailureCode::ResourceExceeded);
    const std::array unsorted{PgFlatNativeStiffnessEntry{1, 2, rational("3")},
                              PgFlatNativeStiffnessEntry{0, 2, rational("2")}};
    const auto invalid = tangent.append(0, 1, unsorted, arithmetic, memory);
    REQUIRE_FALSE(invalid);
    CHECK(invalid.error().code == core::FailureCode::InvalidInput);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    auto cancelled_limits = arithmetic;
    cancelled_limits.cancellation = stop.get_token();
    const auto cancelled = tangent.append(0, 1, first, cancelled_limits, memory, radius);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);
    REQUIRE(tangent.entries().size() == 3);
    CHECK(*tangent.absolute_entry_radius() == radius);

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
TEST_CASE("The first planned original triangle transfers coefficient storage",
          "[R-05][N4-05][negative][verification]") {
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
    using Entry = PgFlatNativeStiffnessEntry;
    auto storage = take(memory.allocate<Entry>(3, core::Operation::EvaluateStructure));
    storage.values()[0] = {0, 1, rational("-2")};
    storage.values()[1] = {1, 1, rational("7")};
    PgFlatNativeStiffnessTriangle original{{}, 0,  3, core::LayerId{1}, 1, std::move(storage),
                                           2,  {}, {}};
    const auto before = memory.allocated_bytes();
    const PgSparseChartIdentity identity{};
    auto tangent = take(PgFlatSparseTangent::prepare(identity, 2, 3, memory));
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    auto cancelled = arithmetic;
    cancelled.cancellation = stop.get_token();
    const auto interrupted = tangent.append_owned(1, 1, original, cancelled, memory);
    REQUIRE_FALSE(interrupted);
    CHECK(interrupted.error().code == core::FailureCode::Cancelled);
    CHECK(tangent.entries().empty());
    CHECK(original.storage.values()[0].newtons_per_metre.sign() == -1);
    REQUIRE(tangent.append_owned(1, 1, original, arithmetic, memory));
    CHECK(memory.allocated_bytes() - before == 2 * sizeof(Entry));
    REQUIRE(tangent.entries().size() == 2);
    CHECK(tangent.entries()[0].row == 3);
    CHECK(tangent.entries()[0].column == 4);
    CHECK(tangent.entries()[0].newtons_per_metre == rational("-2"));
    CHECK(tangent.entries()[1].newtons_per_metre == rational("7"));
    CHECK(original.storage.values()[0].newtons_per_metre.sign() == 0);
    CHECK(original.storage.size() == 3);
    CHECK(original.entries().empty());
}

TEST_CASE("A frozen tangent counts live integer limbs in both buffers and its radius",
          "[V-JOINT][N4-05][verification]") {
    constexpr auto bytes = std::uint64_t{64} << 20;
    core::ResourcePlan memory{bytes};
    const PgReferenceLimits arithmetic{{256, 256, 256, 8, 8, 8192, 32768,
                                        ExactEstimateAdmission{bytes}, ExactTimingMode::Disabled},
                                       10000,
                                       1000,
                                       {}};
    using Z = boost::multiprecision::cpp_int;
    const Z big = Z{1} << 300, divisor = (Z{1} << 281) + 1;
    const auto large = [&] {
        return take(
            ExactRational::from_integer_pair(big.str(), divisor.str(), arithmetic.algebra, memory));
    };
    const auto payload = [](const ExactRational& value) {
        const auto& raw = ExactFactory::value(value).backend();
        REQUIRE(raw.num().capacity() > IntegerBackend::internal_limb_count);
        REQUIRE(raw.denom().capacity() > IntegerBackend::internal_limb_count);
        return (raw.num().capacity() + raw.denom().capacity()) *
               sizeof(boost::multiprecision::limb_type);
    };
    auto tangent = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
    CHECK(take(tangent.frozen_payload()) == 0);
    const std::array first{PgFlatNativeStiffnessEntry{0, 0, large()}};
    REQUIRE(tangent.append(0, 1, first, arithmetic, memory));
    const auto held = payload(tangent.entries().front().newtons_per_metre);
    CHECK(take(tangent.frozen_payload()) == held);
    const std::array second{PgFlatNativeStiffnessEntry{1, 1, large()}};
    REQUIRE(tangent.append(0, 1, second, arithmetic, memory, large()));
    REQUIRE(tangent.entries().size() == 2);
    const auto active = payload(tangent.entries()[0].newtons_per_metre) +
                        payload(tangent.entries()[1].newtons_per_metre);
    const auto radius = payload(*tangent.absolute_entry_radius());
    CHECK(take(tangent.frozen_payload()) == held + active + radius);
}

TEST_CASE("Whole patch assembly stages overlaps before publishing every sparsity pattern",
          "[R-05][N4-05][negative][verification]") {
    constexpr auto bytes = std::uint64_t{64} << 20;
    core::ResourcePlan memory{bytes};
    const PgReferenceLimits arithmetic{{256, 256, 256, 8, 8, 8192, 32768,
                                        ExactEstimateAdmission{bytes}, ExactTimingMode::Disabled},
                                       10000,
                                       1000,
                                       {}};
    const auto rational = [&](int x) {
        return take(
            ExactRational::from_integer_pair(std::to_string(x), "1", arithmetic.algebra, memory));
    };
    using Entry = PgFlatNativeStiffnessEntry;
    auto storage = take(memory.allocate<Entry>(6, core::Operation::EvaluateStructure));
    PgFlatNativeStiffnessTriangle input{{}, 0,  3, core::LayerId{1}, 1, std::move(storage),
                                        0,  {}, {}};
    constexpr std::array<int, 6> values{1, 2, 3, 4, 5, 6};
    constexpr std::array<int, 6> increments{-1, 3, -3, 5, -5, 7};
    const auto fill = [&](unsigned mask, const auto& numbers, int sign) {
        input.used = 0;
        std::size_t k = 0;
        for (core::Index col = 0; col < 3; ++col)
            for (core::Index row = 0; row <= col; ++row, ++k)
                if (mask & (1U << k))
                    input.storage.values()[input.used++] = {row, col, rational(sign * numbers[k])};
        input.entry_radius = rational(1);
    };
    const auto verify = [&](const auto& tangent, unsigned before, unsigned add, int radius) {
        std::size_t k = 0, slot = 0;
        for (core::Index col = 0; col < 3; ++col)
            for (core::Index row = 0; row <= col; ++row, ++k) {
                const int expected = ((before & (1U << k)) ? values[k] : 0) +
                                     ((add & (1U << k)) ? increments[k] : 0);
                if (expected == 0)
                    continue;
                REQUIRE(slot < tangent.entries().size());
                const auto& entry = tangent.entries()[slot++];
                CHECK(entry.row == row);
                CHECK(entry.column == col);
                CHECK(entry.newtons_per_metre == rational(expected));
            }
        CHECK(slot == tangent.entries().size());
        CHECK(*tangent.absolute_entry_radius() == rational(radius));
    };
    // A compact pattern gives up its coefficient slots when a dense pattern
    // replaces it. A second dense pattern then reuses the entire allocation.
    {
        PgFlatSparseTangent::Workspace workspace{memory};
        auto compact = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        fill(5, values, 1);
        REQUIRE(compact.append_owned(0, 1, input, arithmetic, memory, &workspace));
        workspace.retire(compact);
        CHECK(compact.entries().empty());
        fill(63, values, 1);
        auto dense = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        core::ResourcePlan foreign{bytes};
        const auto wrong = dense.append_owned(0, 1, input, arithmetic, foreign, &workspace);
        REQUIRE_FALSE(wrong);
        CHECK(wrong.error().code == core::FailureCode::InvalidInput);
        CHECK(foreign.allocated_bytes() == 0);
        REQUIRE(input.entries().size() == 6);
        REQUIRE(dense.append_owned(0, 1, input, arithmetic, memory, &workspace));
        verify(dense, 63, 0, 1);
        for (std::size_t i = 0; i < 6; ++i)
            CHECK(input.storage.values()[i].newtons_per_metre.sign() == (i < 2 ? 1 : 0));
        const auto* slots = dense.entries().data();
        auto transferred = std::move(dense);
        PgFlatSparseTangent::Workspace unrelated{memory};
        unrelated.retire(transferred);
        verify(transferred, 63, 0, 1);
        auto destination = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        destination = std::move(transferred);
        workspace.retire(destination);
        CHECK(destination.entries().empty());
        auto replay = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        fill(51, increments, 1);
        input.entry_radius = {};
        const auto start = memory.allocated_bytes();
        REQUIRE(replay.append_owned(0, 1, input, arithmetic, memory, &workspace));
        CHECK(memory.allocated_bytes() == start);
        CHECK(replay.entries().data() == slots);
        verify(replay, 0, 51, 0);
        fill(12, increments, 1);
        REQUIRE(replay.append_owned(0, 1, input, arithmetic, memory, &workspace));
        verify(replay, 0, 63, 1);
    }
    // Live results survive a second checkout, a different merge allocation
    // and destruction of the issuing workspace.
    {
        auto first = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        auto second = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        {
            PgFlatSparseTangent::Workspace workspace{memory};
            fill(1, values, 1);
            REQUIRE(first.append_owned(0, 1, input, arithmetic, memory, &workspace));
            fill(5, values, 1);
            REQUIRE(second.append_owned(0, 1, input, arithmetic, memory, &workspace));
            workspace.retire(first);
            verify(first, 1, 0, 1);
            fill(10, increments, 1);
            REQUIRE(second.append_owned(0, 1, input, arithmetic, memory, &workspace));
            workspace.retire(second);
            verify(second, 5, 10, 2);
            auto third = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
            fill(7, values, 1);
            REQUIRE(third.append_owned(0, 1, input, arithmetic, memory, &workspace));
            const auto fixed = std::move(third);
            fill(7, values, 1);
            auto fourth = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
            REQUIRE(fourth.append_owned(0, 1, input, arithmetic, memory, &workspace));
            verify(fixed, 7, 0, 1);
            first = std::move(fourth);
        }
        verify(first, 7, 0, 1);
        verify(second, 5, 10, 2);
    }
    // A compact first pattern covers later subsets, but not new keys.
    {
        auto compact = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
        fill(5, values, 1);
        REQUIRE(compact.append_owned(0, 1, input, arithmetic, memory));
        const auto* original = compact.entries().data();
        fill(1, increments, 1);
        REQUIRE(compact.append_owned(0, 1, input, arithmetic, memory));
        CHECK(compact.entries().data() == original);
        CHECK(input.entries().empty());
        verify(compact, 5, 1, 2);
        fill(10, increments, 1);
        REQUIRE(compact.append_owned(0, 1, input, arithmetic, memory));
        verify(compact, 5, 11, 3);
    }
    for (unsigned before = 0; before < 64; ++before) {
        for (unsigned add = 0; add < 64; ++add) {
            CAPTURE(before, add);
            auto tangent = take(PgFlatSparseTangent::prepare({}, 1, 6, memory));
            const auto first = before | 0b101101U;
            fill(first, values, 1);
            REQUIRE(tangent.append_owned(0, 1, input, arithmetic, memory));
            const auto* published = tangent.entries().data();
            fill(first ^ before, values, -1);
            REQUIRE(tangent.append_owned(0, 1, input, arithmetic, memory));
            if (before == 63 && add == 63) {
                fill(add, increments, 1);
                auto limited = arithmetic;
                limited.maximum_partition_visits = 12;
                const auto interrupted = tangent.append_owned(0, 1, input, limited, memory);
                REQUIRE_FALSE(interrupted);
                CHECK(interrupted.error().code == core::FailureCode::ResourceExceeded);
                CHECK(input.entries().empty());
                verify(tangent, before, 0, 2);
            }
            fill(add, increments, 1);
            REQUIRE(tangent.append_owned(0, 1, input, arithmetic, memory));
            CHECK(input.entries().empty());
            CHECK(tangent.entries().data() == published);
            verify(tangent, before, add, 3);
        }
    }
}
} // namespace

TEST_CASE("Flat transpose reuses a lower fraction only after an exact signed comparison",
          "[R-05][N4-05][negative]") {
    constexpr auto bytes = std::uint64_t{64} << 20;
    core::ResourcePlan memory{bytes};
    const PgReferenceLimits limits{{256, 256, 256, 8, 8, 8192, 32768, ExactEstimateAdmission{bytes},
                                    ExactTimingMode::Disabled},
                                   10000,
                                   1000,
                                   {}};
    ReferenceArithmetic math{limits, memory};
    // Columns 0..3 are complete. Column 1 lacks row 4, column 2 stores
    // an explicit zero there, and column 3 has a negative coefficient.
    const std::array<core::Index, 5> offsets{0, 2, 3, 5, 8};
    const std::array<core::Index, 8> rows{0, 4, 2, 1, 4, 0, 3, 4};
    const auto fraction = [&](std::string_view numerator) {
        return take(ExactRational::from_integer_pair(numerator, "7", limits.algebra, memory));
    };
    const std::array values{fraction("1"),   fraction("3"), fraction("3"),
                            ExactRational{}, fraction("1"), fraction("-3")};
    const std::array<core::Index, 4> ends{2, 3, 4, 6};
    const PgFlatLowerView lower{offsets, rows, values, ends};
    const auto before = memory.allocated_bytes();
    const Integer factor = Integer{1} << 511;
    const Integer denominator = 7 * factor;
    const Integer numerator = 3 * factor;
    const auto lookup = [&](std::size_t row, const Integer& sum, std::uint64_t cap = 8192) {
        return lower.match(row, sum, denominator, cap, math);
    };
    CHECK(lookup(0, numerator) == &values[1]);
    CHECK(lookup(3, -numerator) == &values[5]);
    CHECK(lookup(3, numerator) == nullptr);
    CHECK(lookup(0, numerator + 1) == nullptr);
    CHECK(lookup(0, numerator - 1) == nullptr);
    CHECK(lookup(0, 0) == nullptr);
    CHECK(lookup(1, numerator) == nullptr);
    CHECK(lookup(2, numerator) == nullptr);
    CHECK(lookup(4, numerator) == nullptr);
    CHECK(lookup(5, numerator) == nullptr);
    CHECK(lookup(0, numerator, 515) == nullptr);
    CHECK(lookup(0, numerator, 516) == &values[1]);
    CHECK(memory.allocated_bytes() == before);
}
