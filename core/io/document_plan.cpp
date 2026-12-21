#include "io/document_plan.hpp"

#include <climits>
#include <limits>
#include <vector>

namespace uvlas::io::document_detail {
namespace {
using Count = std::uint64_t;
// All terms are nonnegative. A checked upper limit on the largest
// intermediate is computed by factoring the two affine event costs.
struct Linear {
    Count slope, intercept;
    constexpr Linear operator+(Linear b) const noexcept {
        return {slope + b.slope, intercept + b.intercept};
    }
    constexpr Linear operator*(Count n) const noexcept {
        return {slope * n, intercept * n};
    }
};
constexpr auto known_model() noexcept -> std::optional<ParserPlan> {
    if constexpr (CHAR_BIT != 8 || sizeof(void*) != 8 || sizeof(std::size_t) != 8)
        return {};
    ParserPlan plan{};
    // input-document-resource-contract: patched parser, lexer, concat, exceptions.
    plan.source_hashes[0] = "8f219283e1b1a5ad3dc413acfa33c4ee3901c0366f60676c3a93b0d37aeda7b6";
    plan.source_hashes[1] = "9ab10d7a6060e048842465836c9f11ec3b064125197f388e2e9792f7ca1211f2";
    plan.source_hashes[2] = "666b4e48add7381f4b995cd451d3923c1a6b261d633dd9c9ad6f80e54298020b";
    plan.source_hashes[3] = "5c9b21e0a13ac0bab8dea676b9804d739dfd2adc24f036f97ab243ef70e2aae7";
#if defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && defined(_M_X64) &&                 \
    _MSVC_STL_VERSION == 145 && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2)
    plan.library = ParserPlan::Library::Msvc;
    plan.revision = _MSVC_STL_UPDATE;
    plan.iterator_debug = _ITERATOR_DEBUG_LEVEL;
    // vector, xstring, std_exception.cpp, vcruntime_exception.h
    plan.source_hashes[4] = "b254d6fc250164a9f4e71ea66e2c1e9401cb2bf8b0056550fd92135518450b51";
    plan.source_hashes[5] = "ab80a6b60196246d1c8653e6d55f78e3cbaaf4207860a37cf6996cdc833eea7a";
    plan.source_hashes[6] = "cc401650d7cd6fdefbfaec65b6cb83e504b2617a89bae3a42871ac9960eb09c3";
    plan.source_hashes[7] = "0dd3dcc67b655fbfc96708f131c9e7f86416d2db95fd33b1e7acc8489f2c32d4";
    return plan;
#elif defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                       \
    (__GLIBCXX__ == 20240908 || __GLIBCXX__ == 20240801) && _GLIBCXX_USE_CXX11_ABI == 1 &&         \
    !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)
    if constexpr (sizeof(unsigned long) != 8)
        return {};
    plan.library = ParserPlan::Library::Gnu;
    plan.revision = __GLIBCXX__;
    // vector, vector.tcc, bit vector, string.tcc, COW exception, COW string
    plan.source_hashes[4] = "b896547442cc7fa6e6eea35f94a64e0b32431e1e3d8abee301bd5aa1f5ff8c0f";
    plan.source_hashes[5] = "dc5dad860d9f9add7ccbbea1e67f315c6f0f74d6398ccdd6459391a976cd0dc2";
    plan.source_hashes[6] =
        __GLIBCXX__ == 20240908
            ? "7abd919ef3579f6199fb87981f80239e25ec57bc0f80e16e0ca792d44bb14f29"
            : "a5e4a8743d833591f6809d5d2bdb9998f7f681c1248a5e2c49623676d29ab4ea";
    plan.source_hashes[7] = "4f8dbb49a708622d994acc0b6ad3e69cf72a746732c4ff2362d078b4699d478d";
    plan.source_hashes[8] = "c40ec114b10ec3a67067d2e5f206cb31d4441afb713bb4d8789d7ec85e107f65";
    plan.source_hashes[9] = "0cb671deeb0d99a38b6171290d056034ef6c2c804078a4fca30b4541f16f4d5b";
    return plan;
#else
    return {};
#endif
}
} // namespace
numeric::Result<ParserPlan> forecast(Count bytes, Count depth,
                                     InputDiagnostic& diagnostic) noexcept {
    auto plan = known_model();
    if (!plan) {
        diagnostic.reason = Reason::UnknownLibrary;
        return std::unexpected(numeric::Failure{numeric::Code::Unsupported, "input.library"});
    }
    constexpr bool msvc =
#ifdef _MSC_VER
        true;
#else
        false;
#endif
    constexpr Count proxy =
#if defined(_MSC_VER) && _ITERATOR_DEBUG_LEVEL != 0
        sizeof(std::_Container_proxy);
#else
        0;
#endif
    constexpr auto s = [](Count offset, Count slope = 0) {
        return Linear{3 * slope, 3 * offset + (msvc ? 32 + proxy : 2)};
    };
    constexpr auto r = [](Count offset) { return Linear{8, offset + (msvc ? 1 : 4121)}; };
    constexpr auto common = s(0, 8) * 4 + s(34) * 2 + s(12) + s(3) + s(0);
    constexpr auto syntax = common + s(92, 8) * 2 + s(170, 8) * 2 + s(31) * 2 + s(32) * 2 + s(16) +
                            s(58) * 2 + s(20) * 2 + s(275, 8) * 2 + r(275);
    constexpr auto range = common + s(26, 8) * 2 + s(60, 8) * 2 + r(60);
    static_assert(syntax.slope >= range.slope && syntax.intercept >= range.intercept);
    constexpr auto cost = syntax + Linear{3, proxy} + s(0, 1);
    constexpr Count bits = msvc ? 32 : 64;
    constexpr Count word = bits / 8;
    constexpr auto maximum = std::numeric_limits<Count>::max();
    const Count fixed =
        cost.intercept + 2 * proxy + 3 * word * (depth / bits + Count{depth % bits != 0});
    if (bytes > (maximum - fixed) / cost.slope) {
        diagnostic.reason = Reason::Limit;
        diagnostic.quota = Quota::Parser;
        return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "input.forecast"});
    }
    plan->forecast = bytes * cost.slope + fixed;
    return *plan;
}
} // namespace uvlas::io::document_detail
