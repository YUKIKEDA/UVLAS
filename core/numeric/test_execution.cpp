#include "numeric/execution.hpp"

#include <catch2/catch_test_macros.hpp>

#include <limits>
namespace {
using namespace uvlas::numeric;
using namespace std::chrono_literals;
using Clock = ExecutionBudget::Clock;
constexpr Clock::time_point epoch{};
constexpr std::uint64_t second = 1000000000;
TEST_CASE("Restoration charges preparation once and never saves host ceilings", "[IO4-06][N4-08]") {
    const ExecutionRecord saved{{10 * second, 20}, {6 * second, 18}};
    auto budget = ExecutionBudget::start(epoch, {12 * second, 30}, saved, 3 * second);
    REQUIRE(budget);
    auto prepared = budget->inspect({}, epoch + 1s);
    REQUIRE(prepared);
    REQUIRE(prepared->spent.nanoseconds == 7 * second);
    REQUIRE(prepared->spent.iterations == 18);
    REQUIRE(budget->begin_iteration({}, epoch + 1s));
    REQUIRE(budget->begin_iteration({}, epoch + 2s));
    auto denied = budget->begin_iteration({}, epoch + 2s);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    REQUIRE(denied.error().resource->kind == ResourceKind::Iterations);
    auto next = budget->inspect({}, epoch + 2s);
    REQUIRE(next);
    REQUIRE(next->spent.nanoseconds == 8 * second);
    REQUIRE(next->spent.iterations == 20);
    REQUIRE(next->limit.nanoseconds == 10 * second);
    REQUIRE(next->limit.iterations == 20);
    REQUIRE(budget->inspect({}, epoch + 3s - 1ns));
    auto late = budget->inspect({}, epoch + 3s);
    REQUIRE_FALSE(late);
    REQUIRE(late.error().code == Code::ResourceExceeded);
    REQUIRE(late.error().resource->kind == ResourceKind::Nanoseconds);
    auto resume = ExecutionBudget::start(epoch + 100h, {12 * second, 30}, *next);
    REQUIRE(resume);
    REQUIRE(resume->inspect({}, epoch + 100h + 2s - 1ns));
    REQUIRE_FALSE(resume->inspect({}, epoch + 100h + 2s));
    REQUIRE_FALSE(resume->begin_iteration({}, epoch + 100h));
}
TEST_CASE("Clock and counter boundaries reject stale data before unsigned arithmetic", "[N4-08]") {
    constexpr auto max = std::numeric_limits<std::uint64_t>::max();
    const ExecutionRecord saved{{max, max}, {max - 2, max - 1}};
    auto b = ExecutionBudget::start(epoch, {max, max}, saved);
    REQUIRE(b);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = b->begin_iteration(stop.get_token(), epoch);
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    REQUIRE(b->begin_iteration({}, epoch));
    REQUIRE_FALSE(b->begin_iteration({}, epoch));
    REQUIRE_FALSE(b->inspect({}, epoch - 1ns));
    REQUIRE(b->inspect({}, epoch + 1ns)->spent.nanoseconds == max - 1);
    REQUIRE_FALSE(b->inspect({}, epoch + 2ns));
    REQUIRE_FALSE(ExecutionBudget::start(epoch, {max - 2, max}, saved));
    REQUIRE_FALSE(ExecutionBudget::start(epoch, {max, max - 2}, saved));
    REQUIRE_FALSE(ExecutionBudget::start(epoch, {max, max}, saved, 0));
    auto corrupt = ExecutionBudget::start(epoch, {max, max}, ExecutionRecord{{2, 3}, {1, 4}});
    REQUIRE_FALSE(corrupt);
    REQUIRE(corrupt.error().code == Code::CheckpointCorrupt);
    auto wide = ExecutionBudget::start(Clock::time_point::min(), {max, 0});
    REQUIRE(wide);
    REQUIRE_FALSE(wide->inspect({}, Clock::time_point::max()));
}
} // namespace
