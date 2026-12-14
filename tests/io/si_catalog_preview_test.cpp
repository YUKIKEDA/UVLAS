#include "si_catalog_path.hpp"
#include "si_catalog_preview.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <iostream>
#include <sstream>

namespace {
using namespace uvlas;
namespace api = io::detail;

struct Capture {
    std::ostringstream output;
    std::streambuf* original = std::cout.rdbuf(output.rdbuf());
    ~Capture() {
        std::cout.rdbuf(original);
    }
    Capture() = default;
    Capture(const Capture&) = delete;
    Capture& operator=(const Capture&) = delete;
    Capture(Capture&&) = delete;
    Capture& operator=(Capture&&) = delete;
};

template <class T>
void fails(const core::Result<T>& result, core::FailureCode code) {
    REQUIRE_FALSE(result);
    CHECK(result.error().code == code);
    CHECK(result.error().operation == core::Operation::PrepareModel);
}

TEST_CASE("SI catalog pointers and inventory admit exact output before publication",
          "[IO4-01][FD-10][negative][verification]") {
    const auto path = std::filesystem::path{UVLAS_R05_FIXTURE_DIR} / "parametric" / "case.json";
    auto source = app::validate_case_file(path);
    REQUIRE(source);
    const auto input = source->input.view();
    REQUIRE(input);
    core::ResourcePlan owner{app::si_host_bytes};
    const auto catalog = io::make_si_catalog(input->schema, app::si_host_limits(), owner, nullptr);
    REQUIRE(catalog);
    const auto count = catalog->size();
    REQUIRE(count);
    REQUIRE(*count == 273);
    const auto original = app::si_catalog_preview(*source);
    REQUIRE(original);
    const auto bytes = original->size();
    const std::string_view wire{original->values().data(), bytes};
    const auto document = nlohmann::json::parse(wire);
    const auto& rows = document.at("quantities");
    REQUIRE(rows.size() == *count);
    core::ResourcePlan scratch{app::si_host_bytes};
    for (std::uint64_t row = 0; row < *count; ++row) {
        CAPTURE(row);
        const auto& pointer =
            rows.at(static_cast<std::size_t>(row)).at("path").get_ref<const std::string&>();
        REQUIRE_FALSE(pointer.empty());
        const auto before = scratch.allocated_bytes();
        fails(api::si_catalog_path(*catalog, row, pointer.size() - 1, scratch),
              core::FailureCode::ResourceExceeded);
        CHECK(scratch.allocated_bytes() == before);
        const auto exact = api::si_catalog_path(*catalog, row, pointer.size(), scratch);
        REQUIRE(exact);
        CHECK(std::string_view{exact->values().data(), exact->size()} == pointer);
        CHECK(scratch.allocated_bytes() - before == pointer.size());
    }
    core::ResourcePlan output{bytes};
    constexpr std::uint64_t steps = 1'000'000;
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source interrupted;
    REQUIRE(interrupted.request_stop());
    fails(api::si_catalog_path(*catalog, *count, bytes, output), core::FailureCode::InvalidInput);
    fails(api::si_catalog_path(*catalog, 0, bytes, output, interrupted.get_token()),
          core::FailureCode::Cancelled);
    fails(api::write_si_catalog(*catalog, bytes, steps, output, interrupted.get_token()),
          core::FailureCode::Cancelled);
    fails(api::write_si_catalog(*catalog, bytes, 0, output), core::FailureCode::ResourceExceeded);
    fails(api::write_si_catalog(*catalog, bytes - 1, steps, output),
          core::FailureCode::ResourceExceeded);
    CHECK(output.allocated_bytes() == 0);
    core::ResourcePlan short_plan{bytes - 1};
    fails(api::write_si_catalog(*catalog, bytes, steps, short_plan),
          core::FailureCode::ResourceExceeded);
    CHECK(short_plan.allocated_bytes() == 0);
    const auto retry = api::write_si_catalog(*catalog, bytes, steps, output);
    REQUIRE(retry);
    CHECK(output.allocated_bytes() == bytes);
    CHECK(std::string_view{retry->values().data(), retry->size()} == wire);
    fails(app::si_catalog_preview(*source, bytes, interrupted.get_token()),
          core::FailureCode::Cancelled);
    {
        const Capture captured;
        const auto status = app::print_si_catalog(path, bytes - 1);
        CHECK(status == 5);
        CHECK(captured.output.str().empty());
    }
    auto& identity = source->identity.source;
    ++identity.byte_count;
    fails(app::si_catalog_preview(*source), core::FailureCode::InvalidInput);
    --identity.byte_count;
    identity.digest.bytes.front() ^= std::byte{1};
    fails(app::si_catalog_preview(*source), core::FailureCode::InvalidInput);
    identity.digest.bytes.front() ^= std::byte{1};
    const auto restored = app::si_catalog_preview(*source, bytes);
    REQUIRE(restored);
    CHECK(std::string_view{restored->values().data(), restored->size()} == wire);
}
} // namespace
