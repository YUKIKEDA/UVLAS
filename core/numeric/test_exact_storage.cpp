#include "numeric/exact_storage.hpp"

#include <catch2/catch_test_macros.hpp>

#include <future>
#include <optional>

namespace {
using namespace uvlas::numeric;
using Word = boost::multiprecision::limb_type;
static_assert(sizeof(ExactInteger) == sizeof(boost::multiprecision::cpp_int));
static_assert(sizeof(ExactRational) == sizeof(boost::multiprecision::cpp_rational));
static_assert(std::numeric_limits<ExactInteger>::digits ==
              std::numeric_limits<boost::multiprecision::cpp_int>::digits);

TEST_CASE("Exact admission includes old storage until a growth succeeds", "[N4-02][R-05]") {
    std::uint64_t needed = 0;
    const auto grow = [](LimbBudget& budget) {
        ExactInteger x = 1;
        x <<= 200;
        const auto first = budget.held();
        REQUIRE(first == (x.backend().capacity() + 1) * sizeof(Word));
        x <<= 1024;
        const auto second = (x.backend().capacity() + 1) * sizeof(Word);
        REQUIRE(budget.held() == second);
        REQUIRE(budget.peak() == first + second);
        REQUIRE(boost::multiprecision::msb(x) == 1224);
    };
    {
        LimbBudget budget(65536);
        grow(budget);
        needed = budget.peak();
        REQUIRE(budget.held() == 0);
    }
    {
        LimbBudget shortfall(needed - 1);
        REQUIRE_THROWS_AS(grow(shortfall), std::bad_alloc);
        REQUIRE(shortfall.denied());
        REQUIRE(shortfall.held() == 0);
    }
    {
        LimbBudget exact(needed);
        grow(exact);
        REQUIRE_FALSE(exact.denied());
        REQUIRE(exact.held() == 0);
        REQUIRE_THROWS_AS((LimbBudget{1}), std::bad_alloc);
        LimbAllocator<Word> allocator;
        REQUIRE_THROWS_AS(
            static_cast<void>(allocator.allocate(std::numeric_limits<std::size_t>::max())),
            std::bad_alloc);
        REQUIRE(exact.held() == 0);
    }
}
TEST_CASE("Rational limbs preserve their values across independent executions", "[N4-02][R-05]") {
    std::optional<ExactRational> earlier;
    {
        LimbBudget budget(65536);
        earlier.emplace((ExactInteger(1) << 520) + 3, (ExactInteger(1) << 211) + 1);
        REQUIRE(budget.held() > 0);
    }
    LimbBudget budget(65536);
    {
        const ExactRational value = *earlier;
        const auto live = budget.held();
        REQUIRE(live > 0);
        earlier.reset();
        REQUIRE(budget.held() == live);
        const boost::multiprecision::cpp_rational reference(
            (boost::multiprecision::cpp_int(1) << 520) + 3,
            (boost::multiprecision::cpp_int(1) << 211) + 1);
        REQUIRE(value.str() == reference.str());
        auto other = std::async(std::launch::async, [&value] {
            LimbBudget small(0);
            try {
                const ExactRational copy = value;
                return copy == 0;
            } catch (const std::bad_alloc&) {
                return small.denied() && small.held() == 0;
            }
        });
        REQUIRE(other.get());
        REQUIRE(budget.held() == live);
        REQUIRE_FALSE(budget.denied());
    }
    REQUIRE(budget.held() == 0);
}
} // namespace

TEST_CASE("External forecasts include borrowed input and pending backend work", "[N4-02][R-05]") {
    using uvlas::numeric::LimbBudget;
    REQUIRE(LimbBudget::admit(1000));
    {
        LimbBudget budget(4096);
        budget.borrow(112);
        REQUIRE(budget.held() == 112);
        REQUIRE(LimbBudget::admit(3984));
        REQUIRE(budget.forecast() == 4096);
        REQUIRE(budget.peak() == 112);
        REQUIRE_FALSE(LimbBudget::admit(3985));
        REQUIRE(budget.held() == 112);
        REQUIRE(budget.denied());
    }
    REQUIRE(LimbBudget::admit(1000));
}
