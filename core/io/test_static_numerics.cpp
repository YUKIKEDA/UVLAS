#include "io/static_numerics.hpp"
#include "io/static_policy.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
using uvlas::structure::PgTriple;
using uvlas::structure::cantilever_test::take;
using uvlas::structure::shell::PlateIntegration;
TEST_CASE("Static policy owns the exact SI scales", "[CS-03]") {
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<StaticNumerics>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
constexpr CatalogLimits limits{tokens, 128, 1000000, 10000, 10000, 10000, 2048, 1000000};
constexpr StaticPlateLimits cap{{tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
                                {tokens, {16384, 100000}, 100000},
                                1000000};
InputDocument doc(const std::string& label, Envelope env) {
    std::ifstream in(std::filesystem::path(UVLAS_NUMERICS_INPUTS) /
                         (label + (env == Envelope::Case ? ".json" : ".si")),
                     std::ios::binary);
    REQUIRE(in.good());
    const std::string data{std::istreambuf_iterator<char>{in}, {}};
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diag;
    return take(read_document(
        std::as_bytes(std::span{data}), {13}, env,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, diag));
}
auto scan(const std::string& label) {
    DocumentBudget budget{500000000};
    std::optional<CatalogIssue> diag;
    return catalog_fields(doc(label, Envelope::Case), limits, budget, {}, diag);
}
StaticPlate plate(const FieldCatalog& catalog, const std::string& label) {
    DocumentBudget budget{500000000};
    std::optional<StaticPlateIssue> issue;
    return take(
        read_static_plate(catalog, doc(label, Envelope::SiRequirements), cap, budget, {}, issue));
}
auto policy(const std::string& label) {
    auto catalog = take(scan(label));
    auto input = plate(catalog, label);
    DocumentBudget budget{5000000};
    std::optional<std::int64_t> issue;
    auto r = read_static_numerics(catalog, input, cap.each.exact, cap.actions, budget, {}, issue);
    REQUIRE(issue.has_value() == !r.has_value());
    if (r) {
        REQUIRE(r->source.digest == input.data().source.digest);
        REQUIRE(r->requirements.digest == input.data().requirements.digest);
    }
    return r;
}
template <class T>
void rejects(const T& r, Code code = Code::InvalidInput) {
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == code);
}
TEST_CASE("Static Newton limits are explicit and never promote an insufficient quadrature",
          "[CS-03][SH-D04][N4-04]") {
    const auto low = take(policy("original"));
    REQUIRE(low.execution.nanoseconds == 10000000000ULL);
    REQUIRE(low.execution.iterations == 1000);
    const auto fractional = take(policy("fractional-time"));
    REQUIRE(fractional.execution.nanoseconds == 2000000001);
    REQUIRE(fractional.execution.iterations == 0);
    rejects(policy("huge-time"), Code::ResourceExceeded);
    REQUIRE(low.primary.surface_degree == 7);
    REQUIRE(low.primary.thickness_points == 7);
    REQUIRE(low.independent.surface_degree == 9);
    REQUIRE(low.independent.thickness_points == 9);
    REQUIRE(low.maximum_subdivisions == 10);
    REQUIRE(low.maximum_iterations == 20);
    REQUIRE(low.maximum_line_searches == 10);
    REQUIRE(low.minimum_step == Rational(1, 1000));
    const auto high = take(policy("high"));
    REQUIRE(high.primary.surface_degree == 36);
    REQUIRE(high.primary.thickness_points == 9);
    REQUIRE(high.independent.surface_degree == 37);
    REQUIRE(high.independent.thickness_points == 10);
    REQUIRE(high.maximum_subdivisions == 0);
    REQUIRE(high.maximum_iterations == 13);
    REQUIRE(high.maximum_line_searches == 7);
    REQUIRE(high.minimum_step == 1);
    REQUIRE(high.absolute == 0);
    REQUIRE(high.relative == Rational(5, 1000000000000000LL));
    REQUIRE(high.correction == Rational(2, 100000000000000LL));
    REQUIRE(high.quadrature_absolute == Rational(4, 1000000000000000LL));
    REQUIRE(high.quadrature_relative == Rational(3, 100000000000000LL));
    // Independent four-cell fixture. Admission is a property of the
    // actual basis, not a hard-coded threshold in the reader.
    namespace fixture = uvlas::structure::cantilever_test;
    const auto p = fixture::make_plate(Rational(1, 50));
    auto prepare = [&](const StaticNumerics& n) {
        return PlateIntegration::prepare(p.trial(), n.primary, n.independent, 256, fixture::plan,
                                         fixture::cap);
    };
    rejects(prepare(low), Code::PrecisionUnresolved);
    REQUIRE(prepare(high));
}
TEST_CASE("Static primary and constraint scales retain distinct SI components", "[CS-02][IO4-01]") {
    const auto x = take(policy("scales"));
    const auto& s = x.scales;
    REQUIRE(s.shell_position == PgTriple{Rational(1, 100), Rational(2, 100), Rational(3, 100)});
    REQUIRE(s.force_balance == PgTriple{4, 5, 6});
    REQUIRE(s.multiplier_work == Rational(1, 1000000));
    REQUIRE(s.reaction_moment[0] == s.multiplier_work);
    REQUIRE(s.reaction_force[0] == Rational(1, 1000));
    REQUIRE(s.constraint_position[1] == Rational(1, 1000));
    REQUIRE(s.aero);
    REQUIRE(s.aero->wake_position[2] == Rational(1, 1000));
    const auto transport = take(transport_criteria(x));
    for (unsigned k = 0; k < 3; ++k) {
        REQUIRE(transport.wake_position[k] == Rational(1, 1000));
        REQUIRE(transport.scale[k] == Rational(1, 1000));
        REQUIRE(transport.tolerance[k] == Rational(1, 1000000000000000LL));
    }
    REQUIRE(s.aero->circulation == Rational(1, 1000000));
    REQUIRE(s.aero->aero_residual == Rational(1, 1000));
}
TEST_CASE("Missing settings, invalid scales and non-independent rules fail explicitly",
          "[CS-03][IO4-01]") {
    for (auto name : {"missing", "incomplete"})
        rejects(scan(name));
    for (auto name : {"equal", "lower", "zero-step", "large-step", "negative", "budget", "force",
                      "constraint", "duplicate", "absent"}) {
        CAPTURE(name);
        rejects(policy(name));
    }
    rejects(policy("large"), Code::ResourceExceeded);
}
TEST_CASE("Static numerics reject mismatched input and exhausted budgets", "[CS-03]") {
    auto catalog = take(scan("original"));
    auto input = plate(catalog, "original");
    auto other = take(scan("equal"));
    DocumentBudget budget{5000000}, empty{0};
    std::optional<std::int64_t> issue;
    auto read = [&](const FieldCatalog& source, DocumentBudget& b, std::uint64_t actions,
                    std::stop_token stop = {}) {
        return read_static_numerics(source, input, cap.each.exact, actions, b, std::move(stop),
                                    issue);
    };
    rejects(read(other, budget, cap.actions), Code::StaleGeneration);
    rejects(read(catalog, empty, cap.actions), Code::ResourceExceeded);
    rejects(read(catalog, budget, 8), Code::ResourceExceeded);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    rejects(read(catalog, budget, cap.actions, stop.get_token()), Code::Cancelled);
    REQUIRE(read(catalog, budget, cap.actions));
    REQUIRE_FALSE(issue);
}
#endif
} // namespace
