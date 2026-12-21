#include "app/build_info.hpp"
#include "io/environment_chunk.hpp"

#include <boost/hash2/sha2.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cfenv>
#include <xmmintrin.h>
namespace {
using namespace uvlas;
using numeric::Code;
struct Restore {
    std::fenv_t env{};
    unsigned csr = _mm_getcsr();
    Restore() {
        REQUIRE(std::fegetenv(&env) == 0);
    }
    ~Restore() {
        std::fesetenv(&env);
        _mm_setcsr(csr);
    }
};
TEST_CASE("A checkpoint binds the current numerical environment", "[IO4-06][QA-06][QA-07]") {
    Restore guard;
    const auto saved = io::environment_chunk(65536);
    REQUIRE(saved);
    REQUIRE(io::check_environment(*saved));
    const auto length = saved->bytes.size();
    const auto exact = io::environment_chunk(length);
    REQUIRE(exact);
    REQUIRE(*exact == *saved);
    auto reject = [](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    reject(io::environment_chunk(length - 1), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(io::environment_chunk(0, stop.get_token()), Code::Cancelled);
    reject(io::check_environment(*saved, stop.get_token()), Code::Cancelled);
    auto corrupt = *saved;
    corrupt.bytes[0] = 2;
    reject(io::check_environment(corrupt), Code::CheckpointCorrupt);
    auto rehash = [&] {
        boost::hash2::sha2_256 h;
        h.update(corrupt.bytes.data(), length);
        std::ranges::copy(h.result(), corrupt.sha256.begin());
    };
    rehash();
    reject(io::check_environment(corrupt), Code::CheckpointIncompatible);
    corrupt.bytes[0] = 1;
    corrupt.bytes[15] = 255;
    rehash();
    reject(io::check_environment(corrupt), Code::CheckpointCorrupt);
    SECTION("Rounding mode") {
        REQUIRE(std::fesetround(FE_DOWNWARD) == 0);
        reject(io::check_environment(*saved), Code::CheckpointIncompatible);
        REQUIRE(std::fegetround() == FE_DOWNWARD);
    }
    SECTION("Flush to zero") {
        _mm_setcsr(_mm_getcsr() | 0x8000U);
        const auto before = _mm_getcsr();
        const auto info = app::build_info();
        REQUIRE(info);
        REQUIRE_FALSE(info->comparable);
        REQUIRE(_mm_getcsr() == before);
        reject(io::environment_chunk(length), Code::CheckpointIncompatible);
    }
}
} // namespace
