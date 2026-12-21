#include "io/si_interval.hpp"
#include "io/si_value.hpp"

#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <string>
namespace {
using namespace uvlas::io;
using boost::multiprecision::cpp_int;
using uvlas::numeric::Code;
using uvlas::numeric::WordPair;
using Real = boost::multiprecision::cpp_dec_float_100;
constexpr Dimension length_dim{1, 0, 0, 0}, angle_dim{0, 0, 0, 1};
constexpr QuantityLimits limits{{4096, 4096, 19, UINT64_MAX}, {16384, 100000}, 100000};
constexpr Units metres{Length::metre, Mass::kilogram, Time::second, Angle::radian};
constexpr Units degrees{Length::metre, Mass::kilogram, Time::second, Angle::degree};
auto certificate(std::string_view spelling, Units units, Dimension dim, std::string_view absolute,
                 std::string_view relative = "0", std::string_view scale = "1",
                 QuantityLimits cap = limits) {
    auto recipe = SiRecipe::make(DecimalLiteral{spelling}, units, dim, cap.token).value();
    auto s = SiRecipe::requirement(DecimalLiteral{scale}, dim, cap.token).value();
    auto a = SiRecipe::requirement(DecimalLiteral{absolute}, {}, cap.token).value();
    auto r = SiRecipe::requirement(DecimalLiteral{relative}, {}, cap.token).value();
    return interval_detail::certify(recipe, s, a, r, cap, {});
}
Rational center(const ScaledValue& value) {
    if (auto* single = std::get_if<double>(&value.center))
        return Rational(*single);
    auto pair = std::get<WordPair>(value.center);
    return Rational(pair.hi) + Rational(pair.lo);
}
void enclosed(const ScaledValue& value, const Rational& expected, const Rational& tolerance) {
    REQUIRE(value.radius >= 0);
    REQUIRE(value.exponent > -100000);
    REQUIRE(value.exponent < 100000);
    const auto n = static_cast<unsigned>(std::abs(value.exponent));
    const Rational scale =
        value.exponent >= 0 ? Rational(cpp_int(1) << n) : Rational(1, cpp_int(1) << n);
    const Rational c = center(value);
    REQUIRE(abs(c) >= 1);
    REQUIRE(abs(c) < 2);
    REQUIRE(abs(expected - scale * c) <= Rational(value.radius) * scale);
    REQUIRE(Rational(value.radius) * scale <= tolerance);
}
TEST_CASE("Exact dyadic route and directed decimal enclosures", "[IO4-01][FD-01]") {
    auto u = metres;
    u.length = Length::millimetre;
    enclosed(certificate("500", u, length_dim, "0").value(), Rational(1, 2), 0);
    u.length = Length::kilometre;
    enclosed(certificate("0.1", u, length_dim, "0").value(), 100, 0);
    u.length = Length::inch;
    REQUIRE(certificate("1.20", u, length_dim, "0").error().code == Code::PrecisionUnresolved);
    for (auto spelling : {"1.20", "-1.20"}) {
        const Rational exact = Rational(spelling[0] == '-' ? -381 : 381, 12500);
        auto loose = certificate(spelling, u, length_dim, "1e-18", "0", "10").value();
        REQUIRE(std::holds_alternative<double>(loose.center));
        enclosed(loose, exact, Rational(1, cpp_int("100000000000000000")));
        auto tight = certificate(spelling, u, length_dim, "0", "1e-30").value();
        REQUIRE(std::holds_alternative<WordPair>(tight.center));
        enclosed(tight, exact,
                 Rational(abs(exact)) / Rational(cpp_int("1000000000000000000000000000000")));
        REQUIRE(certificate(spelling, u, length_dim, "1e-50").error().code ==
                Code::PrecisionUnresolved);
    }
    auto odd = certificate("9007199254740993", metres, {}, "0").value();
    REQUIRE(std::holds_alternative<WordPair>(odd.center));
    enclosed(odd, cpp_int("9007199254740993"), 0);
    const auto near = certificate("1.99999999999999999999", metres, {}, "1e-16").value();
    REQUIRE(near.exponent == 1);
    REQUIRE(center(near) == 1);
    enclosed(near, Rational(cpp_int("199999999999999999999"), cpp_int("100000000000000000000")),
             Rational(1, 10000000000000000LL));
}
TEST_CASE("Degree powers enclose an independent high precision acos including inverse stiffness",
          "[FD-01][FD-04]") {
    const Real pi = acos(Real(-1));
    for (int exponent : {-2, -1, 1, 2}) {
        const Dimension dim{0, 0, 0, static_cast<std::int16_t>(exponent)};
        auto value = certificate("-180", degrees, dim, "0", "1e-27").value();
        const Real truth = -180 * pow(pi / 180, exponent);
        const Real scale = pow(Real(2), static_cast<int>(value.exponent));
        const Real c = center(value).convert_to<Real>() * scale;
        const Real width = Real(value.radius) * scale;
        REQUIRE(width >= abs(truth - c));
        REQUIRE(width <= abs(truth) * Real("1e-27"));
        REQUIRE(certificate("1", degrees, dim, "0").error().code == Code::PrecisionUnresolved);
    }
    auto zero = certificate("-0.0e-3", degrees, angle_dim, "0").value();
    REQUIRE(center(zero) == 0);
    REQUIRE(zero.exponent == 0);
    REQUIRE(zero.radius == 0);
}
TEST_CASE("Exponents remain scaled, finite budget failures stay distinct", "[IO4-01][N4-08]") {
    auto tiny = certificate("1e-4096", metres, {}, "0", "1e-28").value();
    auto huge = certificate("1e4096", metres, {}, "0", "1e-28").value();
    cpp_int power = 1;
    for (int i = 0; i < 4096; ++i)
        power *= 10;
    enclosed(tiny, Rational(1, power),
             Rational(1, power * cpp_int("10000000000000000000000000000")));
    enclosed(huge, Rational(power), Rational(power, cpp_int("10000000000000000000000000000")));
    REQUIRE(certificate("1e9223372036854775807", metres, {}, "1").error().code ==
            Code::PrecisionUnresolved);
    REQUIRE(certificate("1e-9223372036854775808", metres, {}, "1").error().code ==
            Code::PrecisionUnresolved);
    auto cap = limits;
    cap.exact.bits = 1;
    REQUIRE(certificate("3", metres, {}, "0", "0", "1", cap).error().code ==
            Code::ResourceExceeded);
    cap.work = 1;
    REQUIRE(certificate("3", metres, {}, "1", "0", "1", cap).error().code ==
            Code::ResourceExceeded);
}
TEST_CASE("Ties round to even and an adjacent budget changes precision", "[N4-08][IO4-01]") {
    const auto source = SiRecipe::make(CaseFraction{"9007199254740993", "9007199254740992"}, metres,
                                       {}, limits.token)
                            .value();
    const auto one = SiRecipe::requirement(DecimalLiteral{"1"}, {}, limits.token).value();
    const auto zero = SiRecipe::requirement(DecimalLiteral{"0"}, {}, limits.token).value();
    // One-ULP neighbors of 2^-53, independently supplied as dyadic fractions.
    const auto attempt = [&](std::string_view n, std::string_view d) {
        const auto a = SiRecipe::requirement(RequirementFraction{n, d}, {}, limits.token).value();
        return interval_detail::certify(source, one, a, zero, limits, {}).value();
    };
    const auto at = attempt("1", "9007199254740992");
    REQUIRE(std::get<double>(at.center) == 1.0);
    REQUIRE(at.radius == 0x1p-53);
    const auto two = SiRecipe::requirement(DecimalLiteral{"2"}, {}, limits.token).value();
    const auto half =
        SiRecipe::requirement(RequirementFraction{"1", "18014398509481984"}, {}, limits.token)
            .value();
    REQUIRE(std::holds_alternative<double>(
        interval_detail::certify(source, two, half, zero, limits, {}).value().center));
    REQUIRE(std::holds_alternative<WordPair>(
        interval_detail::certify(source, one, half, zero, limits, {}).value().center));
    // The exact relative tolerance is 2^-53 here, but this non-dyadic
    // coefficient has a strictly smaller outward lower endpoint.
    const auto relative =
        SiRecipe::requirement(RequirementFraction{"1", "9007199254740993"}, {}, limits.token)
            .value();
    REQUIRE(std::holds_alternative<WordPair>(
        interval_detail::certify(source, one, zero, relative, limits, {}).value().center));
    const auto below = attempt("9007199254740991", "81129638414606681695789005144064");
    REQUIRE(std::get<WordPair>(below.center).lo == 0x1p-53);
    REQUIRE(below.radius == 0);
    const auto above = attempt("4503599627370497", "40564819207303340847894502572032");
    REQUIRE(std::get<double>(above.center) == 1.0);
    const auto near = certificate("1.000000000000000000000000000001", metres, {}, "1e-39").value();
    REQUIRE(std::holds_alternative<WordPair>(near.center));
    const cpp_int ten30("1000000000000000000000000000000");
    enclosed(near, Rational(ten30 + 1, ten30), Rational(1, ten30 * 1000000000));
}

TEST_CASE("Combined SI factors use the dimension assigned to each component", "[FD-01][FD-04]") {
    const Units units{Length::foot, Mass::pound, Time::minute, Angle::degree};
    const Dimension pressure{-1, 1, -2, 0};
    const auto value = certificate("2", units, pressure, "1e-30").value();
    const Rational truth = Rational(2 * 45359237, 100000000) * Rational(1250, 381) / 3600;
    enclosed(value, truth, Rational(1, cpp_int("1000000000000000000000000000000")));
    const auto curvature = certificate("1", units, {-1, 0, 0, 0}, "1e-27").value();
    enclosed(curvature, Rational(1250, 381), Rational(1, cpp_int("1000000000000000000000000000")));
    auto near_zero = certificate("1e-400", metres, {}, "1e-1000", "1e-29").value();
    auto near_max = certificate("1e400", metres, {}, "1e-1000", "1e-29").value();
    cpp_int exponent = 1;
    for (int i = 0; i < 400; ++i)
        exponent *= 10;
    const cpp_int reciprocal("100000000000000000000000000000");
    enclosed(near_zero, Rational(1, exponent), Rational(1, exponent * reciprocal));
    enclosed(near_max, Rational(exponent), Rational(exponent, reciprocal));
}

#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
struct Fixture {
    DocumentBudget budget{10000000};
    InputDocument parse(const std::string& text, Envelope type, SourceId id = {7}) {
        std::optional<InputDiagnostic> diagnostic;
        return read_document(
                   std::as_bytes(std::span(text)), id, type,
                   {4096, 16, 256, 128, 256, 128, 4096, Admission::EstimateAdmission, 2000000},
                   budget, diagnostic)
            .value();
    }
    const std::string input =
        R"({"schema":"uvlas.case/1","units":{"length":"mm","mass":"kg","time":"s","angle":"deg"},"model":{"x":500,"z":-0,"d":1.200e+0,"t":{"numerator":"02","denominator":"003"}},"flow":null,"analysis":{},"observations":[],"numerics":{},"resources":{},"output":{}})";
    InputDocument source = parse(input, Envelope::Case);
    NodeView model = source.root()->find("model").value();
    SiRows requirements() {
        std::string hash;
        constexpr std::string_view hex = "0123456789abcdef";
        const auto identity = source.identity().value();
        for (auto byte : identity.digest) {
            hash += hex[byte / 16];
            hash += hex[byte % 16];
        }
        auto request = parse(R"({"schema":"uvlas.si-requirements/1","source_byte_count":)" +
                                 std::to_string(input.size()) + R"(,"source_sha256":")" + hash +
                                 R"(","quantities":[
              {"path":"/model/t","dimension":[0,0,0,0],"si_scale":"1","absolute":"0","relative":"1e-30"},
              {"path":"/model/d","dimension":[1,0,0,0],"si_scale":"2","absolute":"1e-25","relative":"0"},
              {"path":"/model/z","dimension":[0,0,0,1],"si_scale":"1","absolute":"0","relative":"0"},
              {"path":"/model/x","dimension":[1,0,0,0],"si_scale":"1","absolute":"0","relative":"0"}]})",
                             Envelope::SiRequirements);
        const SiTarget targets[]{{model.find("x").value(), "/model/x", length_dim},
                                 {model.find("z").value(), "/model/z", angle_dim},
                                 {model.find("d").value(), "/model/d", length_dim},
                                 {model.find("t").value(), "/model/t", {}}};
        std::optional<SiMapIssue> diagnostic;
        return match_si_rows(source, request, targets,
                             {limits.token, 8, 64, 256, 100000, 100000, 100000, 64}, budget, {},
                             diagnostic)
            .value();
    }
    auto get(std::string_view name) {
        return convert_quantity(source, requirements(), model.find(name).value(), limits, {})
            .value();
    }
};
TEST_CASE("The matched quantity owns both recipes, respecting units and exact input tokens",
          "[IO4-01][CS-03]") {
    const auto x = Fixture{}.get("x");
    REQUIRE(x.original.source() == "500");
    REQUIRE(x.original.units().length == Length::millimetre);
    REQUIRE(x.scale.units().length == Length::metre);
    enclosed(x.value, Rational(1, 2), 0);
    const auto z = Fixture{}.get("z");
    REQUIRE(z.original.source() == "-0");
    REQUIRE(z.original.pi_power() == 1);
    REQUIRE(center(z.value) == 0);
    const auto d = Fixture{}.get("d");
    REQUIRE(d.original.source() == "1.200e+0");
    REQUIRE(d.absolute.source() == "1e-25");
    enclosed(d.value, Rational(3, 2500), Rational(2, cpp_int("10000000000000000000000000")));
    const auto t = Fixture{}.get("t");
    REQUIRE(t.original.source() == "02");
    REQUIRE(t.original.divisor() == "003");
    enclosed(t.value, Rational(2, 3), Rational(2, 3 * cpp_int("1000000000000000000000000000000")));
}
TEST_CASE("Foreign owners and failed attempts do not alter earlier conversions", "[CS-03][N4-08]") {
    Fixture a, b;
    auto rows = a.requirements();
    auto first = a.model.find("x").value();
    auto other = b.model.find("x").value();
    auto result = convert_quantity(a.source, rows, first, limits, {});
    REQUIRE(result);
    REQUIRE_FALSE(convert_quantity(a.source, rows, other, limits, {}));
    REQUIRE_FALSE(convert_quantity(a.source, rows, a.model, limits, {}));
    auto wrong = a.parse(a.input + " ", Envelope::Case);
    REQUIRE_FALSE(
        convert_quantity(wrong, rows, wrong.root()->find("model")->find("x").value(), limits, {}));
    auto different_id = a.parse(a.input, Envelope::Case, {8});
    REQUIRE_FALSE(convert_quantity(
        different_id, rows, different_id.root()->find("model")->find("x").value(), limits, {}));
    std::stop_source stop;
    stop.request_stop();
    REQUIRE(convert_quantity(a.source, rows, first, limits, stop.get_token()).error().code ==
            Code::Cancelled);
    enclosed(result->value, Rational(1, 2), 0);
}
#endif
} // namespace
