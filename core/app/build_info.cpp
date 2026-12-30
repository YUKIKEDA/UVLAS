#include "app/build_info.hpp"

#include "numeric/owned_array.hpp"

#include <Eigen/Core>
#include <boost/version.hpp>
#include <nlohmann/json.hpp>

#include <array>
#include <bit>
#include <cfenv>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <span>
#include <string_view>
#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
#endif
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <gnu/libc-version.h>
#include <link.h>
#include <sys/utsname.h>
#endif

namespace uvlas::app {
namespace {
// Only primitive fields and fixed groups occur here. Keep deterministic
// key ordering and JSON escaping without parsing a generated document or
// allocating a temporary array during JSON object destruction.
class Object {
    std::map<std::string, std::string> fields_;

public:
    template <class T>
    void set(const char* key, const T& value) {
        fields_[key] = nlohmann::json(value).dump();
    }
    void set(const char* key, const Object& value) {
        fields_[key] = value.dump();
    }
    [[nodiscard]] std::string dump() const {
        std::string result = "{";
        for (const auto& [key, value] : fields_) {
            if (result.size() != 1)
                result += ',';
            result += nlohmann::json(key).dump() + ":" + value;
        }
        return result + '}';
    }
};
#include "build_stamp.inc"
using numeric::Code;
std::string version(unsigned major, unsigned minor, unsigned patch) {
    return std::to_string(major) + "." + std::to_string(minor) + "." + std::to_string(patch);
}
#ifdef _WIN32
std::string runtime_version(const wchar_t* module) {
    const auto handle = GetModuleHandleW(module);
    if (!handle)
        throw Code::Unsupported;
    std::array<wchar_t, 32768> path{};
    const auto n = GetModuleFileNameW(handle, path.data(), static_cast<DWORD>(path.size()));
    if (!n || n >= path.size())
        throw Code::Unsupported;
    DWORD unused = 0;
    const auto count = GetFileVersionInfoSizeW(path.data(), &unused);
    if (!count || count > (1U << 22))
        throw Code::Unsupported;
    numeric::Array<unsigned char> data(count);
    void* ptr = nullptr;
    UINT bytes = 0;
    if (!GetFileVersionInfoW(path.data(), 0, count, data.data()) ||
        !VerQueryValueW(data.data(), L"\\", &ptr, &bytes) || bytes < sizeof(VS_FIXEDFILEINFO))
        throw Code::Unsupported;
    const auto& info = *static_cast<const VS_FIXEDFILEINFO*>(ptr);
    return version(HIWORD(info.dwFileVersionMS), LOWORD(info.dwFileVersionMS),
                   HIWORD(info.dwFileVersionLS)) +
           "." + std::to_string(LOWORD(info.dwFileVersionLS));
}
#else
// Record the versions actually mapped by the dynamic loader. Exclude paths
// and load addresses. The build ID distinguishes distributions' patch sets.
struct Libraries {
    std::array<std::string, 3> ids;
    bool failed = false;
    bool dynamic_cxx = false;
};
int inspect_library(dl_phdr_info* info, std::size_t, void* context) noexcept {
    auto& libs = *static_cast<Libraries*>(context);
    try {
        if (!info->dlpi_name)
            return 0;
        const std::string_view path = info->dlpi_name;
        const auto name = path.substr(path.rfind('/') + 1);
        constexpr std::array<std::string_view, 3> names{"libc.so.", "libm.so.", "libstdc++.so."};
        for (std::size_t j = 0; j < names.size(); ++j) {
            if (!name.starts_with(names[j]))
                continue;
            libs.dynamic_cxx |= j == 2;
            for (unsigned i = 0; i < info->dlpi_phnum; ++i) {
                const auto& p = info->dlpi_phdr[i];
                if (p.p_type != PT_NOTE || p.p_memsz < 16)
                    continue;
                bool readable = false;
                for (unsigned k = 0; k < info->dlpi_phnum; ++k) {
                    const auto& load = info->dlpi_phdr[k];
                    if (load.p_type == PT_LOAD && (load.p_flags & PF_R) &&
                        load.p_vaddr <= p.p_vaddr && load.p_memsz >= p.p_memsz &&
                        p.p_vaddr - load.p_vaddr <= load.p_memsz - p.p_memsz)
                        readable = true;
                }
                if (!readable)
                    continue;
                std::span<const unsigned char> notes(
                    reinterpret_cast<const unsigned char*>(info->dlpi_addr + p.p_vaddr), p.p_memsz);
                while (notes.size() >= 12) {
                    ElfW(Nhdr) header{};
                    std::memcpy(&header, notes.data(), sizeof(header));
                    notes = notes.subspan(sizeof(header));
                    const auto size = [](std::size_t n) { return (n + 3) & ~std::size_t{3}; };
                    const auto start = size(header.n_namesz);
                    const auto end = start + size(header.n_descsz);
                    if (end > notes.size())
                        break;
                    if (header.n_type == NT_GNU_BUILD_ID && header.n_namesz == 4 &&
                        std::memcmp(notes.data(), "GNU", 4) == 0 && header.n_descsz > 0 &&
                        header.n_descsz <= 64) {
                        constexpr std::string_view digits = "0123456789abcdef";
                        auto& id = libs.ids[j];
                        if (!id.empty()) {
                            libs.failed = true;
                            return 1;
                        }
                        for (auto byte : notes.subspan(start, header.n_descsz)) {
                            id.push_back(digits[byte >> 4]);
                            id.push_back(digits[byte & 15U]);
                        }
                    }
                    notes = notes.subspan(end);
                }
            }
        }
        return 0;
    } catch (...) {
        libs.failed = true;
        return 1;
    }
}
#endif
} // namespace
numeric::Result<BuildInfo> build_info() noexcept try {
    Object data;
    add_stamp(data);
    data.set("schema", "uvlas.build-info/1");
    data.set("configuration", UVLAS_CONFIG);
    data.set("compiler", UVLAS_COMPILER);
    Object dependencies;
    dependencies.set("eigen",
                     version(EIGEN_MAJOR_VERSION, EIGEN_MINOR_VERSION, EIGEN_PATCH_VERSION));
    dependencies.set(
        "boost", version(BOOST_VERSION / 100000, BOOST_VERSION / 100 % 1000, BOOST_VERSION % 100));
    dependencies.set("nlohmann_json",
                     version(NLOHMANN_JSON_VERSION_MAJOR, NLOHMANN_JSON_VERSION_MINOR,
                             NLOHMANN_JSON_VERSION_PATCH));
    data.set("dependencies", dependencies);
    bool comparable = known_commit && !std::string_view(UVLAS_CONFIG).empty();
#if defined(__AVX512F__)
    constexpr auto isa = "avx512f";
#elif defined(__AVX2__)
    constexpr auto isa = "avx2";
#elif defined(__AVX__)
    constexpr auto isa = "avx";
#elif defined(__SSE4_2__)
    constexpr auto isa = "sse4.2";
#else
    constexpr auto isa = "sse2";
#endif
    data.set("instruction_set", isa);
#ifdef _WIN32
    data.set("platform", "Windows x64");
    data.set("platform_key", "windows-x64-msvc" + std::to_string(_MSC_VER / 100) + "." +
                                 std::to_string(_MSC_VER % 100) + "-" + isa);
    data.set("floating_point", "/fp:strict");
    Object runtime;
    runtime.set("kernel32", runtime_version(L"kernel32.dll"));
    runtime.set("msvc_stl", _MSVC_STL_UPDATE);
#ifdef _DLL
#ifdef _DEBUG
    runtime.set("ucrt", runtime_version(L"ucrtbased.dll"));
    runtime.set("msvcp", runtime_version(L"msvcp140d.dll"));
    runtime.set("vcruntime", runtime_version(L"vcruntime140d.dll"));
#else
    runtime.set("ucrt", runtime_version(L"ucrtbase.dll"));
    runtime.set("msvcp", runtime_version(L"msvcp140.dll"));
    runtime.set("vcruntime", runtime_version(L"vcruntime140.dll"));
#endif
#else
    runtime.set("static_msvc", _MSC_FULL_VER);
#endif
#else
    utsname os{};
    if (uname(&os) != 0)
        throw Code::Unsupported;
    data.set("platform", std::string(os.sysname) + " " + os.machine);
    data.set("platform_key", "linux-x64-gnu" + std::to_string(__GNUC__) + "." +
                                 std::to_string(__GNUC_MINOR__) + "-" + isa);
    data.set("floating_point", "-ffp-contract=off -fno-fast-math");
    Libraries libs{};
    dl_iterate_phdr(inspect_library, &libs);
    if (!libs.dynamic_cxx && archive_hash[0])
        libs.ids[2] = std::string("archive-sha256:") + archive_hash;
    for (const auto& id : libs.ids)
        comparable &= !id.empty();
    comparable &= !libs.failed;
    Object runtime;
    runtime.set("kernel", os.release);
    runtime.set("glibc", gnu_get_libc_version());
    runtime.set("libstdcxx_headers", __GLIBCXX__);
    runtime.set("libc_id", libs.ids[0]);
    runtime.set("libm_id", libs.ids[1]);
    runtime.set("libstdcxx_id", libs.ids[2]);
#endif
    data.set("runtime", runtime);
#if defined(__x86_64__) || defined(_M_X64)
    const auto control = _mm_getcsr() & 0xffc0U;
    data.set("mxcsr_control", control);
    comparable &= control == 0x1f80U;
#else
    throw Code::Unsupported;
#endif
    const auto rounding = std::fegetround();
    data.set("rounding", rounding);
    std::fenv_t saved{};
    if (std::feholdexcept(&saved) != 0)
        throw Code::Unsupported;
    const volatile double tiny = std::numeric_limits<double>::denorm_min(),
                          normal = std::numeric_limits<double>::min();
    const volatile double half = .5;
    const volatile double produced = normal * half, consumed = tiny * 0x1p52;
    const bool gradual =
        std::bit_cast<std::uint64_t>(static_cast<double>(produced)) == (1ULL << 51) &&
        consumed == normal;
    if (std::fesetenv(&saved) != 0)
        throw Code::Unsupported;
    data.set("gradual_underflow", gradual);
    comparable &= rounding == FE_TONEAREST && gradual;
    data.set("workers", 1);
    data.set("eigen_parallel", false);
    data.set("comparable", comparable);
    return BuildInfo{data.dump(), comparable};
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "build.info"));
} catch (Code c) {
    return std::unexpected(numeric::Failure(c, "build.info"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::Unsupported, "build.info"));
}
} // namespace uvlas::app
