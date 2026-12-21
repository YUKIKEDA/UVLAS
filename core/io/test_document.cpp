#include "io/document.hpp"
#include "io/document_plan.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <future>
#include <string>
#include <utility>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
using namespace std::string_view_literals;
constexpr auto si = Envelope::SiRequirements;
constexpr auto sample =
    R"({"schema":"uvlas.si-requirements/1","source_byte_count":0,"source_sha256":"","quantities":[1.20e-3]})"sv;
[[maybe_unused]] constexpr auto base =
    R"({"schema":"uvlas.case/1","units":{},"model":{},"flow":null,"analysis":{},"observations":[],"numerics":{},"resources":{},"output":{}})"sv;
constexpr InputLimits generous{4096,   64, 256, 128, 512, 128, 2048, Admission::EstimateAdmission,
                               2000000};
template <class T>
concept BorrowRvalue = requires(T t) { std::move(t).root(); };
static_assert(!BorrowRvalue<InputDocument> && !std::is_copy_constructible_v<InputDocument>);
struct Fixture {
    DocumentBudget budget{10000000};
    std::optional<InputDiagnostic> error;
    auto read(std::string_view text, Envelope kind = si, InputLimits limits = generous) {
        return read_document(std::as_bytes(std::span(text)), SourceId{0}, kind, limits, budget,
                             error);
    }
    InputDiagnostic rejected(std::string_view text, Reason reason, Code code = Code::InvalidInput,
                             Envelope kind = si, InputLimits limits = generous) {
        const auto doc = read(text, kind, limits);
        REQUIRE_FALSE(doc);
        REQUIRE(doc.error().code == code);
        REQUIRE_FALSE(doc.error().parent);
        REQUIRE(error);
        REQUIRE(error->reason == reason);
        REQUIRE(error->source.value == 0);
        return *error;
    }
};
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))

TEST_CASE("An owned snapshot survives parser destruction and relocation", "[IO4-01][IO4-02]") {
    // hashlib.sha256 of the exact 100-byte literal, without a newline.
    constexpr SourceDigest known{0xb0, 0xd0, 0x58, 0x35, 0x85, 0x2b, 0x48, 0x09, 0x11, 0x9a, 0x8d,
                                 0x63, 0xb7, 0x96, 0xfe, 0x17, 0x7c, 0x3f, 0xb1, 0x96, 0x11, 0xc7,
                                 0x11, 0x47, 0x6d, 0xae, 0xc5, 0x14, 0x44, 0xd7, 0xdc, 0x09};
    auto original = Fixture{}.read(std::string(sample));
    REQUIRE(original);
    auto owned = std::move(*original);
    REQUIRE_FALSE(original->root());
    REQUIRE_FALSE(original->identity());
    REQUIRE(original->snapshot().empty());
    REQUIRE(owned.identity()->digest == known);
    REQUIRE(owned.identity()->bytes == 100);
    REQUIRE(std::ranges::equal(owned.snapshot(), std::as_bytes(std::span(sample))));
    REQUIRE(owned.root()->size() == 4);
    const auto values = owned.root()->find("quantities");
    REQUIRE(values->ordinal() == 4);
    REQUIRE(std::get<DecimalToken>(values->first()->value()).spelling == "1.20e-3");
    const auto changed = Fixture{}.read(std::string(sample) + "\r\n");
    REQUIRE(changed);
    REQUIRE(changed->identity()->digest != known);
    REQUIRE(owned.identity()->digest == known);
    const auto worker = []() { return Fixture{}.read(sample).value().identity()->digest; };
    auto result = std::async(std::launch::async, worker);
    REQUIRE(worker() == known);
    REQUIRE(result.get() == known);
}

TEST_CASE("Depth first storage preserves direct children, escaped keys and numeric events",
          "[IO4-01]") {
    const auto input =
        std::string(base.substr(0, base.size() - 1)) +
        R"(,"initial":{"initial":null,"\u0000":"a\u0000b","文字":"\uD83D\uDE80"},"restart":{"initial":false},"provenance":[[],{},true,"",0,-0,-9223372036854775808,18446744073709551615,9007199254740993,18446744073709551616,1e-999,1.0,1e0,"00018446744073709551615","18446744073709551616","+1","1 ","1e2","１"]})";
    auto doc = Fixture{}.read(input, Envelope::Case);
    REQUIRE(doc);
    const auto root = doc->root().value();
    REQUIRE(root.size() == 12);
    REQUIRE_FALSE(root.key());
    REQUIRE_FALSE(root.next());
    auto object = root.find("initial").value();
    REQUIRE(std::holds_alternative<ObjectTag>(object.value()));
    REQUIRE(object.size() == 3);
    auto child = object.first().value();
    REQUIRE(std::holds_alternative<std::monostate>(child.value()));
    REQUIRE(child.key() == "initial");
    REQUIRE(child.next()->key() == "\0"sv);
    REQUIRE(std::get<std::string_view>(child.next()->value()) == "a\0b"sv);
    REQUIRE(std::get<std::string_view>(child.next()->next()->value()) == "🚀");
    REQUIRE_FALSE(child.next()->next()->next());
    REQUIRE_FALSE(std::get<bool>(object.next()->first()->value()));
    auto array = object.next()->next().value();
    REQUIRE(array.size() == 19);
    auto item = array.first().value();
    REQUIRE(std::holds_alternative<ArrayTag>(item.value()));
    REQUIRE_FALSE(item.first());
    auto advance = [&] { item = item.next().value(); };
    advance();
    REQUIRE(std::holds_alternative<ObjectTag>(item.value()));
    advance();
    REQUIRE(std::get<bool>(item.value()));
    REQUIRE_FALSE(read_index(item));
    advance();
    REQUIRE(std::get<std::string_view>(item.value()).empty());
    REQUIRE_FALSE(read_id(item));
    advance();
    REQUIRE(std::get<std::uint64_t>(item.value()) == 0);
    REQUIRE_FALSE(read_id(item));
    advance();
    REQUIRE(std::get<std::int64_t>(item.value()) == 0);
    REQUIRE(read_index(item).value() == 0);
    advance();
    REQUIRE(std::get<std::int64_t>(item.value()) == INT64_MIN);
    REQUIRE_FALSE(read_index(item));
    advance();
    REQUIRE(std::get<std::uint64_t>(item.value()) == UINT64_MAX);
    REQUIRE_FALSE(read_index(item));
    advance();
    REQUIRE(read_index(item).value() == 9007199254740993LL);
    for (auto raw : {"18446744073709551616", "1e-999", "1.0", "1e0"}) {
        advance();
        REQUIRE(std::get<DecimalToken>(item.value()).spelling == raw);
        REQUIRE_FALSE(read_index(item));
    }
    advance();
    REQUIRE(read_id(item).value() == UINT64_MAX);
    REQUIRE_FALSE(read_index(item));
    while (item.next()) {
        advance();
        REQUIRE_FALSE(read_id(item));
    }
}

TEST_CASE("SAX failure precedes envelope checks and owns only known positions", "[IO4-01]") {
    Fixture f;
    REQUIRE(f.rejected("", Reason::Syntax).byte == 0);
    REQUIRE(f.rejected("{", Reason::Syntax).byte == 1);
    REQUIRE(f.rejected("\xef\xbb\xbf{}", Reason::Bom).byte == 0);
    for (auto text : {"{}\0"sv, "\xff\xfe{\0"sv, "\x00\x00\xfe\xff"sv})
        f.rejected(text, Reason::RawZero);
    f.rejected("\"\xff\"", Reason::Utf8);
    for (auto text :
         {R"("\uDC00")", R"("\uD800")", R"("\u00xy")", R"("ill-formed UTF-8; last read: '\q")"})
        f.rejected(text, Reason::Escape);
    for (auto text :
         {"\"surrogate\n\"", "null {}", "{}//comment", "[0,]", "NaN", "Infinity", "{\"x\":1,}"})
        f.rejected(text, Reason::Syntax);
    f.rejected("1e999", Reason::NumberRange, Code::Nonfinite);
    f.rejected("null", Reason::RootType);
    auto duplicate = f.rejected(R"({"schema":null,"\u0073chema":)", Reason::Duplicate);
    REQUIRE(duplicate.event == 3);
    REQUIRE_FALSE(duplicate.byte);
    f.rejected(R"({"x":{"a":true,"a":false}})", Reason::Duplicate);
    f.rejected(R"({"schema":"unknown","x":1})", Reason::UnsupportedSchema, Code::Unsupported);
    f.rejected(R"({"schema":null,"z":0})", Reason::SchemaType);
    REQUIRE(f.rejected(R"({"z":null,"a":1})", Reason::UnknownKey).event == 3);
    REQUIRE(f.rejected("{}", Reason::MissingKey).missing_field == 0);
    REQUIRE(f.rejected(R"({"schema":"uvlas.case/1"})", Reason::MissingKey, Code::InvalidInput,
                       Envelope::Case)
                .missing_field == 1);
    f.rejected(sample, Reason::UnsupportedSchema, Code::Unsupported, Envelope::Case);
    f.rejected(base, Reason::UnsupportedSchema, Code::Unsupported);
    REQUIRE(f.read(base, Envelope::Case));
    REQUIRE_FALSE(f.error);
}

TEST_CASE("Every required root field is checked in contract order", "[IO4-01][IO4-02]") {
    Fixture f;
    auto check = [&](std::string_view input, Envelope type,
                     std::span<const std::string_view> names) {
        for (std::size_t i = 0; i < names.size(); ++i) {
            std::string text(input);
            const auto first = text.find(names[i]);
            REQUIRE(first != std::string::npos);
            const auto comma = text.find(',', first);
            if (comma == std::string::npos)
                text.erase(first - 1, text.size() - first);
            else
                text.erase(first, comma - first + 1);
            auto diagnostic = f.rejected(text, Reason::MissingKey, Code::InvalidInput, type);
            REQUIRE(diagnostic.missing_field == i);
            REQUIRE_FALSE(diagnostic.event);
        }
    };
    constexpr std::string_view fields[]{R"("schema")",   R"("units")",     R"("model")",
                                        R"("flow")",     R"("analysis")",  R"("observations")",
                                        R"("numerics")", R"("resources")", R"("output")"};
    constexpr std::string_view requests[]{R"("schema")", R"("source_byte_count")",
                                          R"("source_sha256")", R"("quantities")"};
    check(base, Envelope::Case, fields);
    check(sample, si, requests);
}

TEST_CASE("Seven quotas and the two allocation plans are independent", "[IO4-01][N4-08]") {
    Fixture f;
    constexpr InputLimits exact{100, 2, 6, 4, 23, 7, 76, Admission::EstimateAdmission, 100000};
    auto good = f.read(sample, si, exact);
    REQUIRE(good);
    REQUIRE(good->within_quotas(exact));
    DocumentBudget clone_budget{100000};
    auto copy = good->clone(clone_budget);
    REQUIRE(copy);
    REQUIRE(copy->within_quotas(exact));
    auto parser = good->identity()->parser;
#ifdef _MSC_VER
    REQUIRE(parser.forecast == 30853 + (_ITERATOR_DEBUG_LEVEL == 0 ? 0 : 28 * 16));
#else
    REQUIRE(parser.forecast == 34235);
#endif
    constexpr std::array fields{&InputLimits::source,       &InputLimits::depth,
                                &InputLimits::nodes,        &InputLimits::members,
                                &InputLimits::string_bytes, &InputLimits::decimal_bytes,
                                &InputLimits::text_bytes};
    constexpr std::array names{Quota::Source, Quota::Depth,   Quota::Nodes, Quota::Members,
                               Quota::String, Quota::Decimal, Quota::Text};
    // 69 decoded key/schema bytes, 7 token bytes, plus 3 bytes for U+7FFC.
    std::string utf8(sample);
    utf8.replace(utf8.find(R"("")"), 2, R"("\u7ffc")");
    auto decoded = exact;
    decoded.source = utf8.size();
    decoded.text_bytes = 79;
    Fixture utf8_fixture;
    REQUIRE(utf8_fixture.read(utf8, si, decoded));
    --decoded.text_bytes;
    REQUIRE(utf8_fixture.rejected(utf8, Reason::Limit, Code::ResourceExceeded, si, decoded).quota ==
            Quota::Text);
    auto charged = f.budget.charged;
    for (std::size_t i = 0; i < fields.size(); ++i) {
        for (const std::uint64_t cap : std::array{std::uint64_t{0}, (exact.*fields[i]) - 1}) {
            auto trial = exact;
            trial.*fields[i] = cap;
            REQUIRE_FALSE(good->within_quotas(trial));
            REQUIRE_FALSE(copy->within_quotas(trial));
            auto diag = f.rejected(sample, Reason::Limit, Code::ResourceExceeded, si, trial);
            REQUIRE(diag.quota == names[i]);
            REQUIRE(diag.limit == cap);
            REQUIRE(diag.digest.has_value() == (i != 0));
        }
    }
    REQUIRE(f.budget.charged > charged);
    auto trial = exact;
    trial.parser_bytes = parser.forecast;
    f.budget = {charged};
    REQUIRE(f.read(sample, si, trial));
    REQUIRE(f.rejected(sample, Reason::Limit, Code::ResourceExceeded, si, trial).quota ==
            Quota::Storage);
    f.budget = {charged - 1};
    REQUIRE(f.rejected(sample, Reason::Limit, Code::ResourceExceeded, si, trial).quota ==
            Quota::Storage);
    --trial.parser_bytes;
    REQUIRE(f.rejected(sample, Reason::Limit, Code::ResourceExceeded, si, trial).quota ==
            Quota::Parser);
    trial.mode = Admission::RequireProvenBound;
    f.rejected(sample, Reason::Unproven, Code::Unsupported, si, trial);
    trial.mode = static_cast<Admission>(3);
    f.rejected(sample, Reason::InvalidPolicy, Code::InvalidInput, si, trial);
    trial.depth = UINT64_MAX;
    f.rejected(sample, Reason::Limit, Code::ResourceExceeded, si, trial);
    REQUIRE(f.budget.charged == 0);
    InputDiagnostic diag{};
    REQUIRE_FALSE(document_detail::forecast(INT64_MAX, INT64_MAX, diag));
    REQUIRE(diag.quota == Quota::Parser);
    REQUIRE(good->root()->size() == 4);
}
#else
TEST_CASE("The parser rejects an unqualified allocation model", "[IO4-01]") {
    Fixture f;
    f.rejected(sample, Reason::UnknownLibrary, Code::Unsupported);
    REQUIRE_FALSE(f.error->digest);
    REQUIRE(f.budget.charged == 0);
}
#endif
} // namespace
