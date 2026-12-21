#include "io/nastran.hpp"
#include "io/nastran_si.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
namespace fs = std::filesystem;
TEST_CASE("Bulk Data bytes and lexemes have one owner", "[IO4-01]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<DeckSelection>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<DeckSelection>);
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
    ReferenceInput input;
    RootSnapshots snapshots;
    std::optional<ExternalIssue> failure;
    explicit Inputs(const fs::path& path)
        : input(ReferenceInput::file(path, {7}, acquisition, budget, {}, issue).value()),
          snapshots(
              acquire_root_references(input, {20, 20, 2048, 8, 100000, per, per}, budget, {}, issue)
                  .value()) {}
    auto read(std::uint64_t source) {
        return check_external_json(input.catalog(), snapshots, {source}, limits, budget, {},
                                   failure);
    }
    std::optional<DeckIssue> error;
    static constexpr DeckLimit cap{1048576, 100, 64, 512, 128, 100000};
    auto parse(DeckLimit max = cap, std::stop_token stop = {}) {
        auto table = read(2);
        REQUIRE(table);
        return read_nastran(input.catalog(), snapshots, {1}, *table, max, budget, stop, error);
    }
};
fs::path sample(const char* label) {
    return fs::path(UVLAS_DECK_INPUTS) / label / "case.json";
}
TEST_CASE("Bulk Data retains physical positions and exact lexical forms through continuations",
          "[IO4-03]") {
    auto data = Inputs(sample("mixed")).parse();
    REQUIRE(data);
    auto cards = data->cards();
    REQUIRE(cards.size() == 14);
    REQUIRE(cards[0].type == BulkType::Grid);
    REQUIRE(cards[0].id == 10);
    REQUIRE(cards[0].name.line == 3);
    REQUIRE(cards[0].data[2].text == "0.000000000001");
    REQUIRE(cards[0].data[3].text == "1.D+2");
    REQUIRE(cards[0].data[4].line == 2);
    REQUIRE(cards[0].data[4].column == 24);
    REQUIRE(cards[0].data[5].text == "3");
    REQUIRE(cards[1].data[2].text == "1.0-5");
    REQUIRE(cards[4].type == BulkType::Cord2C);
    REQUIRE(cards[4].data.size() == 11);
    REQUIRE(cards[5].type == BulkType::Cord2R);
    REQUIRE(cards[5].data[8].line == 10);
    REQUIRE(cards[6].type == BulkType::Cord2S);
    REQUIRE(cards[7].type == BulkType::Cquad4);
    REQUIRE(cards[7].data[9].text == "1");
    REQUIRE(cards[8].type == BulkType::Pshell);
    REQUIRE(cards[9].data[1].text == "200000.00000000001");
    REQUIRE(cards[9].data[4].text == "7.85D-9");
    REQUIRE(data->origin().source.value == 1);
    REQUIRE(data->origin().sidecar.source.value == 2);
    REQUIRE(data->bindings().size() == 2);
    REQUIRE(data->bindings()[0].card == 9);
    REQUIRE(data->bindings()[1].card == 7);
    REQUIRE(data->bindings()[1].target == 1);
    auto sets = data->supports();
    REQUIRE(sets.size() == 3);
    REQUIRE(sets[0].set == 33);
    REQUIRE(sets[0].grid == 10);
    REQUIRE(sets[0].mask == 7);
    REQUIRE(sets[1].grid == 20);
    REQUIRE(sets[1].mask == 6);
    REQUIRE(sets[2].grid == 40);
    REQUIRE(sets[2].mask == 38);
}
TEST_CASE("R-05 and independent laminate, beam, concentrated mass and rigid link selections",
          "[IO4-03]") {
    auto plate = Inputs(fs::path(UVLAS_REFERENCE_INPUTS) / "nastran/case.json").parse();
    REQUIRE(plate);
    REQUIRE(plate->cards()[plate->bindings()[1].card].id == 701);
    auto tri = Inputs(sample("laminate")).parse();
    REQUIRE(tri);
    REQUIRE(tri->cards()[7].type == BulkType::Ctria3);
    REQUIRE(tri->cards()[8].type == BulkType::Pcomp);
    REQUIRE(tri->cards()[9].type == BulkType::Mat8);
    auto direct = Inputs(sample("direct")).parse();
    REQUIRE(direct);
    REQUIRE(direct->supports().size() == 2);
    REQUIRE(direct->supports()[1].mask == 32);
    auto reversed = Inputs(sample("reversed")).parse();
    REQUIRE(reversed);
    REQUIRE(reversed->bindings().size() == 3);
    REQUIRE(reversed->bindings()[1].target == 2);
    auto chain = Inputs(sample("chain")).parse();
    REQUIRE(chain);
    REQUIRE(chain->bindings().size() == 4);
    REQUIRE(chain->cards()[chain->bindings()[0].card].id == 104);
    REQUIRE(chain->bindings()[0].target == 4);
    auto full = Inputs(sample("assembly")).parse();
    REQUIRE(full);
    REQUIRE(full->bindings().size() == 6);
    REQUIRE(full->cards()[full->bindings()[4].card].type == BulkType::Conm2);
    REQUIRE(full->cards()[full->bindings()[5].card].type == BulkType::Rbe2);
    REQUIRE(full->cards()[7].data[8].text == "YESA");
}
TEST_CASE("A single malformed reference, token or assignment rejects the entire deck", "[IO4-03]") {
    for (auto label : {"missing-half",
                       "duplicate-grid",
                       "duplicate-eid",
                       "cycle",
                       "missing-cd",
                       "missing-node",
                       "repeat-node",
                       "missing-axis",
                       "wrong-property",
                       "missing-material",
                       "ratio",
                       "exponent",
                       "nan",
                       "bad-motion",
                       "repeat-component",
                       "missing-set",
                       "duplicate-set",
                       "nested",
                       "id-size",
                       "arity",
                       "mid",
                       "unknown-eid",
                       "missing-grid",
                       "missing-axis-component",
                       "extra-component",
                       "unknown-set",
                       "omitted",
                       "ply-count",
                       "material-type",
                       "wrong-order",
                       "bad-member",
                       "bad-mass",
                       "bad-station",
                       "wrong-kind"}) {
        CAPTURE(label);
        Inputs inputs(sample(label));
        auto result = inputs.parse();
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::InvalidInput);
        REQUIRE(inputs.error->line.has_value());
    }
    for (auto label : {"unsupported", "unadopted"}) {
        auto result = Inputs(sample(label)).parse();
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::Unsupported);
    }
}
TEST_CASE("Admission, cancellation and stale sidecars preserve the authenticated parent",
          "[IO4-03]") {
    Inputs a(sample("mixed")), b(sample("chain"));
    auto side = a.read(2), other = b.read(2);
    REQUIRE(side);
    REQUIRE(other);
    auto read = [&](const CheckedJson& table, DeckLimit max, DocumentBudget& budget,
                    std::stop_token stop = {}) {
        return read_nastran(a.input.catalog(), a.snapshots, {1}, table, max, budget, stop, a.error);
    };
    auto cap = Inputs::cap;
    auto stale = read(*other, cap, a.budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    std::stop_source source;
    source.request_stop();
    auto stopped = read(*side, cap, a.budget, source.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    DocumentBudget budget{50000000};
    auto valid = read(*side, cap, budget);
    REQUIRE(valid);
    DocumentBudget short_by_one{budget.charged - 1}, exact{budget.charged};
    auto denied = read(*side, cap, short_by_one);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    REQUIRE(read(*side, cap, exact));
    cap.bytes = valid->bytes().size();
    cap.lines = 19;
    cap.cards = 14;
    cap.fields = 0;
    for (auto& card : valid->cards())
        cap.fields += card.data.size();
    cap.expansions = 6;
    REQUIRE(read(*side, cap, a.budget));
    for (auto member : {&DeckLimit::bytes, &DeckLimit::lines, &DeckLimit::cards, &DeckLimit::fields,
                        &DeckLimit::expansions, &DeckLimit::work}) {
        auto small = cap;
        if (member == &DeckLimit::work)
            small.work = 0;
        else
            --(small.*member);
        auto result = read(*side, small, a.budget);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::ResourceExceeded);
    }
    REQUIRE(read(*side, cap, a.budget));
    REQUIRE_FALSE(a.error);
}
TEST_CASE("GRID position uses CP, sidecar units and nested right-handed frames",
          "[IO4-03][FD-09]") {
    auto read = [](const fs::path& path) {
        Inputs data(path);
        auto deck = data.parse();
        auto table = data.read(2);
        REQUIRE(deck);
        REQUIRE(table);
        return nastran_coordinates(*deck, *table, limits, data.budget);
    };
    auto real = read(fs::path(UVLAS_REFERENCE_INPUTS) / "nastran/case.json");
    REQUIRE(real);
    REQUIRE(real->grids().size() == 4);
    REQUIRE(real->grids()[0].metres == DeckPoint{1, 2, 3});
    REQUIRE(real->grids()[1].metres == DeckPoint{1, 4, 3});
    REQUIRE(real->grids()[2].metres == DeckPoint{1, 4, 5});
    REQUIRE(real->grids()[3].metres == DeckPoint{1, 2, 5});
    for (const std::string label : {"nested-rectangular", "inches"}) {
        const Rational unit = label == "inches" ? Rational(127, 5000) : Rational(1, 1000);
        const auto result = read(sample(label.c_str()));
        CAPTURE(label);
        REQUIRE(result);
        REQUIRE(result->frames().size() == 3);
        REQUIRE(result->grids().size() == 4);
        const auto nodes = result->grids();
        REQUIRE(nodes[0].grid == 10);
        REQUIRE(nodes[0].component_frame == 2);
        REQUIRE(nodes[0].metres == DeckPoint{99 * unit, 1003 * unit, 2 * unit});
        REQUIRE(nodes[1].component_frame == 1);
        REQUIRE(nodes[1].metres == DeckPoint{98 * unit, unit, 3 * unit});
        REQUIRE(nodes[2].metres == DeckPoint{unit / 100000, unit, 2 * unit});
        REQUIRE(nodes[3].metres == DeckPoint{unit / 100, unit, -2 * unit});
    }
    auto oblique = read(sample("oblique"));
    REQUIRE(oblique);
    REQUIRE(oblique->grids()[1].metres ==
            DeckPoint{Rational(99, 1000), Rational(2, 1000), Rational(3, 1000)});
    auto fail = [&](const char* label, Code code) {
        auto result = read(sample(label));
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    fail("parallel-axis", Code::GeometryInvalid);
    fail("irrational-axis", Code::PrecisionUnresolved);
    fail("mixed", Code::Unsupported);
}
TEST_CASE("A mismatched sidecar or exhausted conversion budget cannot publish GRID coordinates",
          "[IO4-03][CS-04]") {
    Inputs data(sample("nested-rectangular"));
    auto deck = data.parse();
    auto table = data.read(2);
    auto other = Inputs(sample("inches")).read(2);
    REQUIRE(deck);
    REQUIRE(table);
    REQUIRE(other);
    auto stale = nastran_coordinates(*deck, *other, limits, data.budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    std::stop_source cancel;
    cancel.request_stop();
    auto stopped = nastran_coordinates(*deck, *table, limits, data.budget, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    DocumentBudget exact{10000000};
    REQUIRE(nastran_coordinates(*deck, *table, limits, exact));
    REQUIRE(exact.charged > 0);
    for (int i = 0; i < 4; ++i) {
        auto cap = limits;
        DocumentBudget room{exact.charged};
        if (i == 0)
            --room.capacity;
        if (i == 1)
            cap.work = 0;
        if (i == 2)
            cap.token.bytes = 1;
        if (i == 3)
            cap.exact.bits = 3;
        auto result = nastran_coordinates(*deck, *table, cap, room);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::ResourceExceeded);
    }
    auto owned = std::move(*deck);
    REQUIRE(nastran_coordinates(owned, *table, limits, data.budget));
    auto moved = nastran_coordinates(*deck, *table, limits, data.budget);
    REQUIRE_FALSE(moved);
    REQUIRE(moved.error().code == Code::StaleGeneration);
}
#endif
} // namespace
