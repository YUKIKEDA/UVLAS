#include "io/si_map.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <string>
#include <utility>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
constexpr TokenLimits token_limits{64, 32, 6, 100000};
TEST_CASE("The SI sign test ignores exponent digits and never uses a binary64 center",
          "[IO4-01][CS-02]") {
    for (auto spelling : {"-0", "0.000e+99", "-0e-9999"}) {
        REQUIRE(requirement_sign(DecimalLiteral{spelling}, token_limits).value() == 0);
    }
    REQUIRE(requirement_sign(DecimalLiteral{"1e-9999"}, token_limits).value() == 1);
    REQUIRE(requirement_sign(RequirementFraction{"-1", "999"}, token_limits).value() == -1);
    REQUIRE(requirement_sign(RequirementFraction{"-0", "1"}, token_limits).value() == 0);
    for (auto spelling : {"01", " 0", "1.", "1e", "-", "+1", "1_0", ".5"}) {
        REQUIRE_FALSE(requirement_sign(DecimalLiteral{spelling}, token_limits));
    }
}
// Input document acceptance is qualified only on the audited standard libraries.
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
using Text = std::string_view;
using namespace std::string_view_literals;
constexpr auto original =
    R"({"schema":"uvlas.case/1","units":{},"model":{"a~/":[500,500],"r":{"numerator":"2","denominator":"3"}},"flow":null,"analysis":{},"observations":[],"numerics":{},"resources":{},"output":{}})"sv;
// hashlib.sha256 on original. The order is R, component 1, component 0.
constexpr auto request =
    R"({"schema":"uvlas.si-requirements/1","source_byte_count":187,"source_sha256":"7658b0d19ff0f17120ce91b352ec9188802b3bcc147a5f5d8e265a834742a3b5","quantities":[{"path":"/model/r","dimension":[0,0,0,1],"si_scale":"1e-9999","absolute":"-0e10","relative":"0"},{"path":"/model/a~0~1/1","dimension":[1,0,0,0],"si_scale":"2","absolute":"0","relative":"0"},{"path":"/model/a~0~1/0","dimension":[1,0,0,0],"si_scale":{"numerator":"10","denominator":"20"},"absolute":"1.00e-6","relative":"0"}]})"sv;
constexpr SiMapLimits limits{token_limits, 3, 64, 100, 10000, 10000, 10000, 14};
constexpr InputLimits document_limits{
    4096, 12, 256, 128, 256, 128, 2048, Admission::EstimateAdmission, 2000000};
std::string change(Text from, Text to, Text input = request) {
    std::string result(input);
    auto pos = result.find(from);
    REQUIRE(pos != Text::npos);
    result.replace(pos, from.size(), to);
    return result;
}
struct Fixture {
    DocumentBudget budget{10000000};
    std::optional<SiMapIssue> issue;
    InputDocument parse(Text text, Envelope kind) {
        std::optional<InputDiagnostic> diagnostic;
        return read_document(std::as_bytes(std::span(text)), SourceId{5}, kind, document_limits,
                             budget, diagnostic)
            .value();
    }
    InputDocument source = parse(original, Envelope::Case);
    NodeView model = source.root()->find("model").value();
    NodeView first = model.find("a~/")->first().value();
    std::array<SiTarget, 3> targets{{{first, "/model/a~0~1/0", {1, 0, 0, 0}},
                                     {first.next().value(), "/model/a~0~1/1", {1, 0, 0, 0}},
                                     {model.find("r").value(), "/model/r", {0, 0, 0, 1}}}};
    auto read(Text text = request, SiMapLimits caps = limits) {
        return match_si_rows(source, parse(text, Envelope::SiRequirements), targets, caps, budget,
                             {}, issue);
    }
    void rejects(Text text, Code code = Code::InvalidInput, SiMapLimits caps = limits) {
        auto result = read(text, caps);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
        REQUIRE(issue);
    }
};
TEST_CASE("Each canonical pointer selects one source quantity and owns exact SI literals",
          "[CS-02][IO4-01]") {
    auto result = Fixture{}.read();
    REQUIRE(result);
    auto map = std::move(*result);
    REQUIRE(result->rows().empty());
    REQUIRE_FALSE(result->source());
    REQUIRE(map.source()->bytes == 187);
    auto rows = map.rows();
    REQUIRE(rows.size() == 3);
    REQUIRE(rows[0].pointer == "/model/a~0~1/0");
    const auto f = std::get<RequirementFraction>(rows[0].scale);
    REQUIRE(f.numerator == "10");
    REQUIRE(f.denominator == "20");
    REQUIRE(std::get<DecimalLiteral>(rows[0].absolute).spelling == "1.00e-6");
    REQUIRE(std::get<DecimalLiteral>(rows[1].scale).spelling == "2");
    REQUIRE(std::get<DecimalLiteral>(rows[2].absolute).spelling == "-0e10");
    REQUIRE(std::get<DecimalLiteral>(rows[2].scale).spelling == "1e-9999");
    REQUIRE(rows[2].dimension[3] == 1);
    const auto scale = SiRecipe::requirement(rows[0].scale, rows[0].dimension, token_limits);
    REQUIRE(scale);
    REQUIRE(scale->materialize({1024, 1024}).value() == Rational(1, 2));
}

TEST_CASE("Reject a different source even if it has identical values or field ordinals",
          "[CS-03][IO4-02]") {
    Fixture f;
    f.rejects(change("187", "186"));
    REQUIRE(f.issue->field == SiField::ByteCount);
    f.rejects(change("187", "187.0"));
    for (auto text : {"7658B0", "7658a0", "7658"}) {
        f.rejects(change("7658b0", text));
        REQUIRE(f.issue->field == SiField::Hash);
    }
    auto whitespace = f.parse(std::string(original) + " ", Envelope::Case);
    auto unrelated = f.parse(request, Envelope::SiRequirements);
    REQUIRE_FALSE(match_si_rows(whitespace, unrelated, f.targets, limits, f.budget, {}, f.issue));
    REQUIRE(f.issue->field == SiField::ByteCount);
    auto other = f.parse(change("500", "501", original), Envelope::Case);
    auto doc = f.parse(request, Envelope::SiRequirements);
    REQUIRE_FALSE(match_si_rows(other, doc, f.targets, limits, f.budget, {}, f.issue));
    REQUIRE(f.issue->field == SiField::Hash);
    auto copy = f.parse(original, Envelope::Case);
    REQUIRE_FALSE(match_si_rows(copy, doc, f.targets, limits, f.budget, {}, f.issue));
    REQUIRE(f.issue->field == SiField::Target);
    std::swap(f.targets[0].field, f.targets[1].field);
    f.rejects(request);
    std::swap(f.targets[0].field, f.targets[1].field);
    REQUIRE(f.read());
    REQUIRE_FALSE(f.issue);
}

TEST_CASE("A request is a bijection with exact dimensions and nested schemas", "[CS-02][CS-03]") {
    Fixture f;
    for (auto path :
         {"/model/a~0~1/0", "/model/a~0~1/01", "/model/a~0~2/1", "/model/r/numerator", "/none"}) {
        f.rejects(change("/model/a~0~1/1", path));
    }
    for (auto dim : {"[0,0,0,0]", "[0,0,0,1.0]", "[0,0,0,32768]", "[0,0,0,-32769]", "[0,0,1]",
                     "[0,0,0,true]", "null"})
        f.rejects(change("[0,0,0,1]", dim));
    f.rejects(change(R"("path":)", R"("extra":1,"path":)"));
    f.rejects(change("absolute", "other"));
    f.rejects(change("denominator", "other"));
    f.rejects(change(R"("numerator":)", R"("more":true,"numerator":)"));
    const auto last = request.rfind(",{");
    f.rejects(std::string(request.substr(0, last)) + "]}");
    REQUIRE(f.issue->target == 0);
    REQUIRE(Text(f.issue->path.get(), f.issue->length) == "/model/a~0~1/0");
    auto first_row = f.targets[0];
    f.targets[0] = f.targets[1];
    f.rejects(request);
    f.targets[0] = first_row;
    f.targets[0].pointer = "/model/a~0~1/00";
    f.rejects(request);
}

TEST_CASE("Invalid scales and tolerances never authorize a partial request", "[CS-03][IO4-01]") {
    Fixture f;
    auto accepted = f.read();
    for (auto scale :
         {"2", "false", R"("0")", R"("-0e10")", R"("-1e-9999")", R"("+1")", R"("1.0 ")"})
        f.rejects(change(R"("2")", scale));
    for (auto denominator : {"0", "-1", "01", "+1", "1e0", "1.0"})
        f.rejects(change(R"("20")", std::string("\"") + denominator + "\""));
    f.rejects(change("-0e10", "-1e-100"));
    REQUIRE(f.issue->field == SiField::Absolute);
    f.rejects(change(R"("relative":"0")", R"("relative":"-1")"));
    REQUIRE(f.issue->field == SiField::Relative);
    REQUIRE(f.issue->target == 2);
    REQUIRE(f.issue->request_node);
    REQUIRE(accepted->rows()[2].pointer == "/model/r");
    auto narrow = limits;
    narrow.diagnostic_bytes = 7;
    f.rejects(change("-0e10", "-1e-100"), Code::InvalidInput, narrow);
    REQUIRE(f.issue->path_omitted);
    REQUIRE_FALSE(f.issue->path);
}
TEST_CASE("Row, path, token, storage and cancellation checks precede publication",
          "[N4-08][IO4-02]") {
    Fixture f;
    auto doc = f.parse(request, Envelope::SiRequirements);
    auto call = [&](SiMapLimits cap, DocumentBudget& budget, std::stop_token stop = {}) {
        return match_si_rows(f.source, doc, f.targets, cap, budget, stop, f.issue);
    };
    std::stop_source stop;
    stop.request_stop();
    DocumentBudget budget{100000};
    REQUIRE(call(limits, budget, stop.get_token()).error().code == Code::Cancelled);
    REQUIRE(budget.charged == 0);
    auto tight = limits;
    tight.pointer_bytes = 14;
    tight.literal = {7, 3, 4, 9999};
    tight.text_bytes = 14 + 14 + 8 + 7 + 5 + 1 + 1 + 1 + 1 + 4 + 7 + 1;
    tight.scratch_bytes = 3 * sizeof(SiRow) + 7 * sizeof(std::size_t);
    tight.owned_bytes = sizeof(SiRows) + 3 * sizeof(SiRow) + tight.text_bytes;
    budget.capacity = tight.scratch_bytes + tight.owned_bytes;
    REQUIRE(call(tight, budget));
    REQUIRE(budget.charged == budget.capacity);
    for (auto cap : {&SiMapLimits::rows, &SiMapLimits::pointer_bytes, &SiMapLimits::text_bytes,
                     &SiMapLimits::scratch_bytes, &SiMapLimits::owned_bytes}) {
        auto trial = tight;
        --(trial.*cap);
        f.rejects(request, Code::ResourceExceeded, trial);
    }
    for (auto cap : {&TokenLimits::bytes, &TokenLimits::digits, &TokenLimits::exponent_digits,
                     &TokenLimits::absolute_exponent}) {
        auto trial = tight;
        --(trial.literal.*cap);
        f.rejects(request, Code::ResourceExceeded, trial);
    }
    tight.work = 0;
    f.rejects(request, Code::ResourceExceeded, tight);
    DocumentBudget shortfall{budget.capacity - 1};
    REQUIRE(call(limits, shortfall).error().code == Code::ResourceExceeded);
    REQUIRE(shortfall.charged == tight.scratch_bytes);
    REQUIRE(f.read());
}
#endif
} // namespace
