#include "io/nastran_material.hpp"

#include <catch2/catch_test_macros.hpp>
namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
namespace fs = std::filesystem;
TEST_CASE("MAT1 distinguishes omitted declarations from zero", "[IO4-03]") {
    const Mat1Si m{6, 1, {}, {}, Rational(0), {}};
    REQUIRE_FALSE(m.shear);
    REQUIRE(m.poisson.has_value());
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
constexpr FileLimits per{1048576, 1048577, 32, 1048576};
constexpr AcquisitionLimits acquisition{
    {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
    {{4096, 4096, 16, 1000000}, 128, 1000000, 10000, 10000, 10000, 2048, 1000000},
    per};
constexpr ExternalLimits limits{
    acquisition.input, acquisition.catalog.token, {16384, 100000}, 10000000};
struct Inputs {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    std::optional<ExternalIssue> invalid;
    std::optional<DeckIssue> failure;
    ReferenceInput input;
    RootSnapshots snapshots;
    CheckedJson side;
    DeckSelection deck;
    explicit Inputs(const fs::path& path)
        : input(ReferenceInput::file(path, {7}, acquisition, budget, {}, issue).value()),
          snapshots(
              acquire_root_references(input, {20, 20, 2048, 8, 100000, per, per}, budget, {}, issue)
                  .value()),
          side(check_external_json(input.catalog(), snapshots, {2}, limits, budget, {}, invalid)
                   .value()),
          deck(read_nastran(input.catalog(), snapshots, {1}, side,
                            {1048576, 100, 64, 512, 128, 100000}, budget, {}, failure)
                   .value()) {}
    auto check(const IsotropicLayerSi& layer) {
        return nastran_material(deck, side, layer, limits, budget);
    }
};
fs::path sample(const std::string& suffix) {
    return fs::path(UVLAS_DECK_INPUTS) / ("isotropic" + suffix) / "case.json";
}
Rational thickness() {
    return Rational(254) / 100000;
}
const std::array<Rational, 4>& heights() {
    static const std::array<Rational, 4> h{thickness(), thickness(), thickness(), thickness()};
    return h;
}
IsotropicLayerSi plate() {
    return {1, 1, 200000000000LL, Rational(1) / 4, 7850, heights()};
}
const Mat1Si& present(const std::optional<Mat1Si>& entry) {
    if (!entry)
        FAIL("Missing MAT1 role");
    return *entry;
}
void reject(const auto& result, Code reason) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == reason);
}
TEST_CASE("R-05 PSHELL 90 references external MID 6 and Case material 1", "[IO4-03][FD-04]") {
    auto layer = plate();
    layer.poisson = 0;
    auto result = Inputs(fs::path(UVLAS_REFERENCE_INPUTS) / "nastran" / "case.json").check(layer);
    REQUIRE(result);
    REQUIRE(result->size() == 1);
    const auto& face = result->front();
    REQUIRE(face.element == 701);
    REQUIRE(face.pid == 90);
    REQUIRE(face.full_thickness == thickness());
    REQUIRE(face.membrane);
    const auto& m = present(face.membrane);
    REQUIRE(m.mid == 6);
    REQUIRE(m.material == 1);
    REQUIRE(m.young == 200000000000LL);
    REQUIRE(m.shear == 100000000000LL);
    REQUIRE(m.poisson == 0);
    REQUIRE(m.density == 7850);
    REQUIRE_FALSE(face.bending);
    REQUIRE_FALSE(face.transverse_shear);
    REQUIRE_FALSE(face.coupling);
}
TEST_CASE("PSHELL roles and exact SI conversion preserve only the declared fields",
          "[IO4-03][FD-01]") {
    for (auto suffix : {"", "-si"}) {
        CAPTURE(suffix);
        auto result = Inputs(sample(suffix)).check(plate());
        REQUIRE(result);
        REQUIRE(result->size() == 1);
        const auto& face = result->front();
        REQUIRE(face.full_thickness == thickness());
        for (const auto* use : {&face.membrane, &face.bending, &face.transverse_shear}) {
            REQUIRE(use->has_value());
            const auto& m = present(*use);
            REQUIRE(m.young == 200000000000LL);
            REQUIRE(m.shear == 80000000000LL);
            REQUIRE(m.poisson == Rational(1) / 4);
            REQUIRE(m.density == 7850);
        }
    }
    auto partial = Inputs(sample("-omitted")).check(plate());
    REQUIRE(partial);
    REQUIRE(partial->front().membrane);
    REQUIRE_FALSE(present(partial->front().membrane).shear);
    REQUIRE_FALSE(present(partial->front().membrane).density);
}
TEST_CASE("One changed decimal or unit must fail independently of rounding", "[IO4-03][FD-01]") {
    for (auto suffix : {"-young", "-shear", "-poisson", "-density", "-thickness", "-mass-unit",
                        "-time-unit", "-zero"}) {
        CAPTURE(suffix);
        reject(Inputs(sample(suffix)).check(plate()), Code::InvalidInput);
    }
    Inputs a(sample(""));
    auto layer = plate();
    auto wrong = heights();
    wrong.back() +=
        Rational(1) / boost::multiprecision::pow(boost::multiprecision::cpp_int(10), 32);
    layer.full_thickness = wrong;
    reject(a.check(layer), Code::InvalidInput);
    layer = plate();
    layer.material = 6;
    reject(a.check(layer), Code::InvalidInput);
    layer = plate();
    layer.shell = 701;
    reject(a.check(layer), Code::InvalidInput);
    REQUIRE(a.check(plate()));
}
TEST_CASE("Uncertified equivalent shell behavior is not a physical match", "[IO4-03]") {
    for (auto suffix : {"-multiplier", "-coupling", "-nsm", "-offset"}) {
        CAPTURE(suffix);
        reject(Inputs(sample(suffix)).check(plate()), Code::Unsupported);
    }
    reject(Inputs(fs::path(UVLAS_DECK_INPUTS) / "mixed" / "case.json").check(plate()),
           Code::Unsupported);
}
TEST_CASE("SI material comparison checks provenance, limits, cancellation and retry",
          "[IO4-03][FD-09]") {
    Inputs a(sample("")), b(sample("-young"));
    DocumentBudget budget{50000000};
    auto run = [&](ExternalLimits cap, std::stop_token stop = {}) {
        return nastran_material(a.deck, a.side, plate(), cap, budget, std::move(stop));
    };
    reject(nastran_material(a.deck, b.side, plate(), limits, budget), Code::StaleGeneration);
    REQUIRE(run(limits));
    auto bytes = budget.charged;
    REQUIRE(bytes > 0);
    budget = {bytes - 1};
    reject(run(limits), Code::ResourceExceeded);
    budget = {bytes};
    auto cap = limits;
    cap.exact.bits = 8;
    reject(run(cap), Code::ResourceExceeded);
    cap = limits;
    cap.work = 1;
    reject(run(cap), Code::ResourceExceeded);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    reject(run(limits, stop.get_token()), Code::Cancelled);
    budget = {bytes};
    REQUIRE(run(limits));
}
#endif
} // namespace
