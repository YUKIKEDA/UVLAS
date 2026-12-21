#include "app/catalog.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
namespace fs = std::filesystem;
const fs::path root(UVLAS_REFERENCE_INPUTS);

TEST_CASE("The owned Case keeps the checked external values after a move",
          "[IO4-03][IO4-04][FD-09]") {
    for (const std::string route : {"parametric", "nastran", "gmsh"}) {
        CAPTURE(route);
        auto checked = uvlas::app::load_case(root / route / "case.json");
        REQUIRE(checked);
        auto moved = std::move(*checked);
        REQUIRE(moved.documents().size() == (route == "parametric" ? 1U : 2U));
        std::size_t count = 0;
        for (const auto& doc : moved.documents()) {
            REQUIRE(doc.parent().digest == moved.input().catalog().identity()->digest);
            const auto components = doc.components();
            if (components.empty())
                continue;
            REQUIRE(components.size() == 9);
            REQUIRE(components[1].name == "y");
            REQUIRE(components[1].unit == "m");
            REQUIRE(components[1].value == Rational(1) / 512);
            count += components.size();
        }
        REQUIRE(count == 9);
        REQUIRE(moved.meshes().size() == (route == "gmsh" ? 1U : 0U));
        REQUIRE(moved.decks().size() == (route == "nastran" ? 1U : 0U));
        if (route == "gmsh") {
            const auto& entry = moved.meshes().front();
            REQUIRE(entry.mesh.nodes().size() == 4);
            REQUIRE(entry.mesh.nodes()[2].position[2] == "5000");
            REQUIRE(entry.selection.faces().size() == 1);
            REQUIRE(entry.selection.faces()[0].element.tag == 701);
            REQUIRE(entry.selection.faces()[0].shell == 1);
        } else if (route == "nastran") {
            const auto& entry = moved.decks().front();
            REQUIRE(entry.cards().size() == 7);
            REQUIRE(entry.bindings().size() >= 2);
            const auto row = entry.bindings()[1].card;
            REQUIRE(row < entry.cards().size());
            REQUIRE(entry.cards()[row].id == 701);
            REQUIRE(entry.cards()[0].data.size() >= 3);
            REQUIRE(entry.cards()[0].data[2].text == "1000.0");
        }
    }
}
TEST_CASE("Format checks account for tables, each reader and cancellation", "[IO4-01][CS-04]") {
    using namespace uvlas::app;
    constexpr auto per = acquisition.manifest;
    constexpr CheckedLimits limits{
        {acquisition.input, acquisition.catalog.token, {16384, 100000}, 10000000},
        {1048576, 2, 4, 6, 4, 4, 100000},
        {1048576, 100, 64, 512, 128, 100000},
        10000};
    auto attempt = [&](const std::string& route, CheckedLimits policy, std::uint64_t available,
                       std::stop_token stop = {}) {
        DocumentBudget budget{memory_bytes};
        std::optional<ReferenceIssue> issue;
        auto parent =
            ReferenceInput::file(root / route / "case.json", {1}, acquisition, budget, {}, issue);
        REQUIRE(parent);
        auto source = LoadedCase::capture(std::move(*parent), {20, 20, 2048, 1, 100000, per, per},
                                          budget, {}, issue);
        REQUIRE(source);
        DocumentBudget room{available};
        return CheckedCase::check(std::move(*source), policy, room, stop);
    };
    auto reject = [&](const std::string& route, CheckedLimits policy,
                      std::uint64_t available = memory_bytes) {
        auto result = attempt(route, policy, available);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::ResourceExceeded);
    };
    for (const std::string route : {"parametric", "gmsh", "nastran"}) {
        CAPTURE(route);
        REQUIRE(attempt(route, limits, memory_bytes));
        reject(route, limits, 0);
        auto restricted = limits;
        restricted.work = 1;
        reject(route, restricted);
        restricted = limits;
        restricted.json.input.source = 1;
        reject(route, restricted);
        std::stop_source cancel;
        cancel.request_stop();
        auto stopped = attempt(route, limits, memory_bytes, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
    }
    auto small = limits;
    small.mesh.nodes = 3;
    small.deck.cards = 6;
    reject("gmsh", small);
    reject("nastran", small);
}
} // namespace
