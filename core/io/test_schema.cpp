#include "io/flutter_search.hpp"
#include "io/schema.hpp"
#include "io/si_catalog.hpp"

#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;

TEST_CASE("Catalogs cannot borrow storage from a discarded input", "[CS-03]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<FieldCatalog>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<FieldCatalog>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
using Text = std::string_view;
constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
constexpr CatalogLimits limits{tokens, 128, 1000000, 10000, 10000, 10000, 2048, 1000000};
std::string file(const std::string& name) {
    std::ifstream in(std::filesystem::path(UVLAS_SCHEMA_INPUTS) / name, std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>{in}, {}};
}
InputDocument read(Text source, Envelope kind = Envelope::Case) {
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diag;
    auto doc = read_document(
        std::as_bytes(std::span{source}), {13}, kind,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, diag);
    REQUIRE(doc);
    return std::move(*doc);
}
FieldCatalog scan(Text source) {
    DocumentBudget budget{500000000};
    std::optional<CatalogIssue> diag;
    auto catalog = catalog_fields(read(source), limits, budget, {}, diag);
    if (diag)
        FAIL(diag->family << " at " << diag->node);
    REQUIRE(catalog);
    return std::move(*catalog);
}
TEST_CASE("All R-05 routes match the independent dimensions and converted center bits",
          "[CS-02][IO4-01]") {
    for (std::string route : {"parametric", "gmsh", "nastran"}) {
        CAPTURE(route);
        auto catalog = scan(file(route + ".json"));
        REQUIRE(catalog.quantities().size() == (route == "gmsh" ? 275 : 273));
        DocumentBudget budget{500000000};
        std::optional<SiMapIssue> diag;
        auto rows = catalog.match(
            read(file(route + ".request"), Envelope::SiRequirements),
            {tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512}, budget, {}, diag);
        if (!rows && diag)
            FAIL(static_cast<int>(diag->field) << " at " << diag->target.value_or(999999) << " "
                                               << Text(diag->path.get(), diag->length));
        std::ifstream oracle(std::filesystem::path(UVLAS_SCHEMA_INPUTS) / (route + ".tsv"));
        for (auto& q : catalog.quantities()) {
            std::string path;
            Dimension d;
            for (auto& exp : d)
                exp = 0;
            std::uint64_t high{}, low{};
            int words{}, exponent{};
            oracle >> path >> d[0] >> d[1] >> d[2] >> d[3] >> words >> exponent >> high >> low;
            CAPTURE(path);
            REQUIRE(oracle.good());
            REQUIRE(q.pointer == path);
            REQUIRE(q.dimension == d);
            REQUIRE(rows);
            auto value = catalog.convert(*rows, q.field, {tokens, {16384, 100000}, 100000}, {});
            REQUIRE(value);
            REQUIRE(value->value.exponent == exponent);
            auto& center = value->value.center;
            if (words == 1) {
                REQUIRE(std::holds_alternative<double>(center));
                REQUIRE(std::bit_cast<std::uint64_t>(std::get<double>(center)) == high);
            } else {
                REQUIRE(words == 2);
                REQUIRE(std::holds_alternative<uvlas::numeric::WordPair>(center));
                auto pair = std::get<uvlas::numeric::WordPair>(center);
                REQUIRE(std::bit_cast<std::uint64_t>(pair.hi) == high);
                REQUIRE(std::bit_cast<std::uint64_t>(pair.lo) == low);
            }
        }
    }
}
TEST_CASE("Normative examples including nonzero physical initialization", "[CS-02][CS-04]") {
    for (std::string label :
         {"coupled_transient", "structural_static", "aerodynamic_steady",
          "aerodynamic_prescribed_transient", "coupled_flutter", "coupled_transient_nonzero"}) {
        CAPTURE(label);
        auto catalog = scan(file(label + ".json"));
        REQUIRE(!catalog.quantities().empty());
        if (label == "coupled_transient_nonzero") {
            unsigned found = 0;
            for (auto& q : catalog.quantities()) {
                if (q.pointer == "/initial/perturbation/shells/0/displacement/r/terms/0/value/2") {
                    REQUIRE(q.dimension == Dimension{1, 0, 0, 0});
                    ++found;
                }
                if (q.pointer == "/initial/perturbation/shells/0/velocity/r/terms/0/value/2" ||
                    q.pointer == "/initial/perturbation/velocities/0/tolerance/0") {
                    REQUIRE(q.dimension == Dimension{1, 0, -1, 0});
                    ++found;
                }
            }
            REQUIRE(found == 3);
        }
    }
}
TEST_CASE("Flutter search retains SI intervals, association policy and physical coverage",
          "[CS-02][IO4-01][J1-D07][J1-D08]") {
    auto source = file("coupled_flutter.json");
    auto replace = [&](Text before, Text after) {
        const auto pos = source.find(before);
        REQUIRE(pos != std::string::npos);
        source.replace(pos, before.size(), after);
    };
    replace(R"("length":"m")", R"("length":"cm")");
    replace(R"("time":"s")", R"("time":"ms")");
    replace(R"("angle":"rad")", R"("angle":"deg")");
    replace(
        R"("lower":0,"upper":1)",
        R"("lower":3,"upper":5},{"lower":0,"upper":1},{"lower":4,"upper":6},{"lower":9,"upper":9.000000000000000001)");
    replace(R"("mac_minimum":0)", R"("mac_minimum":1)");
    auto parse = [&](std::stop_token stop = {}, std::uint64_t actions = 10000) {
        const auto catalog = scan(source);
        auto request = si_catalog(catalog, {10000, 2048, 1000000, 1000000});
        REQUIRE(request);
        const auto schema = request->find("si-catalog");
        REQUIRE(schema != Text::npos);
        request->replace(schema, 10, "si-requirements");
        Text conditions = R"(,"si_scale":"1","absolute":"1e-24","relative":"1e-24")";
        std::size_t i = 0;
        for (std::size_t row = 0; row < catalog.quantities().size(); ++row) {
            i = request->find("]}", i);
            if (i == Text::npos)
                FAIL("missing SI catalog row");
            request->insert(i + 1, conditions);
            i += conditions.size() + 2;
        }
        DocumentBudget budget{500000000};
        return read_flutter_search(
            catalog, read(*request, Envelope::SiRequirements),
            {{tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
             {tokens, {16384, 100000}, 100000},
             actions},
            budget, stop);
    };
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = parse(stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    const auto short_budget = parse({}, 1);
    REQUIRE_FALSE(short_budget);
    REQUIRE(short_budget.error().code == Code::ResourceExceeded);
    const auto policy = parse();
    if (!policy)
        FAIL(policy.error().operation.data() << " code " << static_cast<int>(policy.error().code));
    REQUIRE(policy->step == Rational(1, 1000));
    REQUIRE(policy->intervals.size() == 4);
    REQUIRE(policy->intervals[0].lower == 30);
    REQUIRE(policy->intervals[0].upper == 50);
    REQUIRE(policy->intervals[1].lower == 0);
    REQUIRE(policy->intervals[1].upper == 10);
    REQUIRE(policy->intervals[2].lower == 40);
    REQUIRE(policy->intervals[2].upper == 60);
    REQUIRE(policy->intervals[3].lower == 90);
    REQUIRE(policy->intervals[3].upper - policy->intervals[3].lower ==
            Rational(1, 100000000000000000LL));
    REQUIRE(policy->speed_absolute == 10);
    REQUIRE(policy->speed_relative == 0);
    REQUIRE(policy->growth_budget == 1000);
    REQUIRE(policy->mac_minimum == 1);
    REQUIRE(policy->subspace_angle_maximum.original.pi_power() == 1);
    REQUIRE(policy->eigenvalue_absolute == 1000);
    REQUIRE(policy->eigenvalue_relative == 0);
    REQUIRE(policy->maximum_points == 1);
    REQUIRE(policy->maximum_retries == 0);
    REQUIRE(policy->branches.size() == 1);
    const auto& branch = policy->branches.front();
    REQUIRE(branch.id == 1);
    REQUIRE(branch.sweep);
    REQUIRE(branch.sweep->minimum == 10);
    REQUIRE(branch.sweep->initial == 10);
    REQUIRE(branch.sweep->maximum == 10);
    REQUIRE(branch.sweep->speed_scale == 10);
    REQUIRE(branch.sweep->enable_at_limit);
    REQUIRE(policy->covered_branches == std::vector<std::uint64_t>{1});
    REQUIRE(policy->physical_observations == std::vector<std::uint64_t>{1});
    REQUIRE(policy->mode_observations == std::vector<std::uint64_t>{1});
}
TEST_CASE("Beam dimensions use the row and column and preserve layout order", "[FD-04][FD-05]") {
    auto catalog = scan(file("beam.json"));
    auto expect = [&](Text path, Dimension expected) {
        CAPTURE(path);
        for (auto& target : catalog.quantities())
            if (target.pointer == path) {
                REQUIRE(target.dimension == expected);
                return;
            }
        FAIL("missing quantity");
    };
    expect("/model/beams/0/initial_strain/2", {});
    expect("/model/beams/0/initial_strain/3", {-1, 0, 0, 0});
    expect("/model/beams/1/section/stiffness/1/0", {1, 1, -2, 0});
    expect("/model/beams/1/section/stiffness/1/3", {2, 1, -2, 0});
    expect("/model/beams/1/section/stiffness/3/1", {2, 1, -2, 0});
    expect("/model/beams/1/section/stiffness/5/4", {3, 1, -2, 0});
    expect("/model/beams/0/viscosity/4/5", {3, 1, -1, 0});
    expect("/numerics/scales/3/values/0", {1, 0, 0, 0});
    expect("/numerics/scales/3/values/1", {0, 0, 0, 1});
}
TEST_CASE("Bad nested fields and missing typed references stop the whole traversal",
          "[CS-02][CS-04]") {
    auto reject = [](Text before, Text after, const std::string& name = "parametric.json") {
        CAPTURE(before, after);
        auto input = file(name);
        auto offset = input.find(before);
        REQUIRE(offset != std::string::npos);
        input.replace(offset, before.size(), after);
        DocumentBudget budget{500000000};
        std::optional<CatalogIssue> issue;
        auto failed = catalog_fields(read(input), limits, budget, {}, issue);
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == Code::InvalidInput);
        REQUIRE(issue);
    };
    reject(R"(,"first_end":"end")", "", "beam.json");
    reject(R"(,"second_end":"start")", "", "beam.json");
    reject(R"("first":{"kind":"beam")", R"("first":{"kind":"shell")", "beam.json");
    reject(R"("second":{"kind":"beam")", R"("second":{"kind":"shell")", "beam.json");
    reject(R"("id":"2","nodes")", R"("id":"01","nodes")", "beam.json");
    reject(R"("dimensions":[[1,0,0,0])", R"("dimensions":[[32768,0,0,0])", "beam.json");
    reject(R"("values":[1,1])", R"("values":[1])", "beam.json");
    reject("\"origin\"", "\"other\"");
    reject("\"pg\"", "\"PG\"");
    reject("[1,2,3]", "[1,2]");
    reject("[0,0,1]", "[0,1]");
    reject("[1,2,3]", "[true,2,3]");
    reject("\"degree\":[0,0]", "\"degree\":[0.0,0]");
    reject("\"denominator\":\"1\"", "\"denominator\":\"00\"");
    reject("\"material\":\"1\"", "\"material\":\"999999\"");
    reject("\"id\":\"1\"", "\"id\":1");
}
TEST_CASE("Catalog budget and cancellation leave the source available for retry", "[CS-03]") {
    auto doc = read(file("parametric.json"));
    DocumentBudget budget{500000000};
    std::optional<CatalogIssue> issue;
    for (auto member : {&CatalogLimits::depth, &CatalogLimits::work, &CatalogLimits::entities,
                        &CatalogLimits::references, &CatalogLimits::quantities,
                        &CatalogLimits::pointer_bytes, &CatalogLimits::total_path_bytes}) {
        auto small = limits;
        small.*member = 0;
        auto failed = catalog_fields(doc, small, budget, {}, issue);
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == Code::ResourceExceeded);
    }
    DocumentBudget none{};
    auto failed = catalog_fields(doc, limits, none, {}, issue);
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = catalog_fields(doc, limits, budget, stop.get_token(), issue);
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    REQUIRE(catalog_fields(doc, limits, budget, {}, issue));
    REQUIRE_FALSE(issue);
}
#endif
} // namespace
