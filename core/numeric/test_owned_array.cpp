#include "numeric/owned_array.hpp"

#include <catch2/catch_test_macros.hpp>

#include <future>

namespace {
using namespace uvlas::numeric;

TEST_CASE("Array admission charges capacity, growth and independent copies", "[N4-02][R-05]") {
    Array<int> survivor;
    {
        ArrayBudget ledger(16 * sizeof(int), sizeof(int));
        survivor.reserve(3);
        survivor.push_back(1);
        const auto first = survivor.capacity();
        survivor.reserve(5);
        const auto total = first + survivor.capacity() + 1;
        REQUIRE(ArrayBudget::used() == total * sizeof(int));
        std::size_t copied = 0;
        {
            auto copy = survivor;
            REQUIRE(copy == survivor);
            copied = copy.capacity();
            REQUIRE(ArrayBudget::used() == (total + copy.capacity()) * sizeof(int));
        }
        REQUIRE(ArrayBudget::used() == (total + copied) * sizeof(int));
        const auto remaining = 16 - ArrayBudget::used() / sizeof(int);
        REQUIRE(owned_array<int>(remaining));
        REQUIRE(ArrayBudget::used() == 16 * sizeof(int));
        REQUIRE_THROWS_AS(survivor.reserve(12), std::bad_alloc);
        REQUIRE(survivor.front() == 1);
        REQUIRE(ledger.denied());
    }
    auto child = std::async(std::launch::async, [v = std::move(survivor)]() mutable {
        const auto value = v.front();
        Array<int>().swap(v);
        return value;
    });
    REQUIRE(child.get() == 1);
    REQUIRE_THROWS_AS((ArrayBudget{1, 2}), std::bad_alloc);
}

TEST_CASE("Failed nested construction refunds only its own request", "[N4-02][R-05]") {
    struct Failed {
        Failed() {
            auto nested = owned_array<char>(7);
            throw 1;
        }
    };
    ArrayBudget ledger(7 + sizeof(Failed));
    REQUIRE_THROWS_AS(static_cast<void>(owned_array<Failed>(1)), int);
    REQUIRE(ArrayBudget::used() == 7);
    REQUIRE_FALSE(ledger.denied());
    struct Over {
        Over() {
            auto too_many = owned_array<char>(1);
        }
    };
    static_assert(sizeof(Over) == sizeof(Failed));
    REQUIRE_THROWS_AS(static_cast<void>(owned_array<Over>(1)), std::bad_alloc);
    REQUIRE(ledger.denied());
    REQUIRE(ArrayBudget::used() == 7);
}

TEST_CASE("Zero budget and overflow reject before allocation and scopes stay local",
          "[N4-02][R-05]") {
    ArrayBudget ledger(0);
    REQUIRE(ArrayBudget::used() == 0);
    bool called = false;
    auto attempt = [&](std::size_t) {
        called = true;
        return 0;
    };
    REQUIRE_THROWS_AS(ArrayBudget::request<int>(std::numeric_limits<std::size_t>::max(), attempt),
                      std::bad_alloc);
    REQUIRE_THROWS_AS(ArrayBudget::request<int>(1, attempt), std::bad_alloc);
    REQUIRE_FALSE(called);
    REQUIRE(ArrayBudget::request<int>(0, attempt) == 0);
    REQUIRE(called);
    REQUIRE_THROWS_AS((ArrayBudget{1}), std::bad_alloc);
    auto child = std::async(std::launch::async, [] {
        ArrayBudget independent(1);
        auto value = owned_array<char>(1);
        return ArrayBudget::used();
    });
    REQUIRE(child.get() == 1);
    REQUIRE(ArrayBudget::used() == 0);
}
} // namespace
