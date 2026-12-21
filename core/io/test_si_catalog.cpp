#include "io/si_catalog.hpp"
#include "io/si_catalog_detail.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iterator>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
TEST_CASE("SI path escaping separates the pointer from its JSON representation",
          "[CS-03][IO4-01]") {
    std::string key = "a~/\"\\\n\t\x1a";
    key.push_back('\0');
    key += "厚さ";
    std::string pointer, encoded;
    catalog_detail::segment(key, [&](char c) { pointer.push_back(c); });
    catalog_detail::segment("0", [&](char c) { pointer.push_back(c); });
    catalog_detail::quote(pointer, [&](char c) { encoded.push_back(c); });
    REQUIRE(encoded == R"json("/a~0~1\"\\\u000a\u0009\u001a\u0000厚さ/0")json");
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
std::string bytes(const std::string& path) {
    std::ifstream f(std::filesystem::path(UVLAS_SCHEMA_INPUTS) / path, std::ios::binary);
    REQUIRE(f.good());
    return {std::istreambuf_iterator<char>{f}, {}};
}
FieldCatalog load(const std::string& name) {
    const auto raw = bytes(name + ".json");
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diagnostic;
    const auto doc = read_document(
        std::as_bytes(std::span{raw}), {3}, Envelope::Case,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, diagnostic);
    REQUIRE(doc);
    std::optional<CatalogIssue> issue;
    auto result = catalog_fields(
        *doc, {{4096, 4096, 16, 1000000}, 128, 1000000, 10000, 10000, 10000, 2048, 1000000}, budget,
        {}, issue);
    REQUIRE(result);
    return std::move(*result);
}
constexpr SiCatalogLimits cap{10000, 2048, 1000000, 2000000};
TEST_CASE("SI catalog bytes match all independent R-05 paths in input order",
          "[CS-02][CS-03][IO4-01]") {
    for (const std::string name : {"parametric", "gmsh", "nastran", "whitespace"}) {
        CAPTURE(name);
        const auto expected = bytes(name + ".catalog");
        const auto result = [&] {
            auto catalog = load(name);
            REQUIRE(catalog.quantities().size() == (name == "gmsh" ? 275 : 273));
            return si_catalog(catalog, cap);
        }();
        REQUIRE(result);
        REQUIRE(result->size() == expected.size());
        REQUIRE(*result == expected);
    }
    REQUIRE(bytes("whitespace.catalog") != bytes("parametric.catalog"));
}
TEST_CASE("SI catalog limits are inclusive and leave the immutable parent reusable",
          "[CS-03][IO4-01]") {
    const auto catalog = load("gmsh");
    const auto expected = bytes("gmsh.catalog");
    SiCatalogLimits exact{catalog.quantities().size(), 0, 0, expected.size()};
    for (const auto& q : catalog.quantities()) {
        exact.pointer_bytes = std::max<std::uint64_t>(exact.pointer_bytes, q.pointer.size());
        exact.total_path_bytes += q.pointer.size();
    }
    REQUIRE(si_catalog(catalog, exact) == expected);
    for (const auto field : {&SiCatalogLimits::rows, &SiCatalogLimits::pointer_bytes,
                             &SiCatalogLimits::total_path_bytes, &SiCatalogLimits::output_bytes}) {
        auto shortfall = exact;
        --(shortfall.*field);
        const auto fail = si_catalog(catalog, shortfall);
        REQUIRE_FALSE(fail);
        REQUIRE(fail.error().code == Code::ResourceExceeded);
    }
    std::stop_source source; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    source.request_stop();
    const auto stopped = si_catalog(catalog, exact, source.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    REQUIRE(si_catalog(catalog, exact) == expected);
}
#endif
} // namespace
