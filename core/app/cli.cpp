#include "app/build_info.hpp"
#include "app/catalog.hpp"
#include "app/prepare.hpp"

#include <cstdio>
#include <string_view>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
int failure(const char* command, const uvlas::numeric::Failure& f) {
    using uvlas::numeric::Code;
    std::fprintf(stderr, "%s: %s\n", command, f.operation.data());
    if (f.code == Code::GeometryInvalid || f.code == Code::RankUnresolved ||
        f.code == Code::ChartSingular)
        return 3;
    if (f.code == Code::PrecisionUnresolved || f.code == Code::Nonfinite ||
        f.code == Code::FactorizationFailed || f.code == Code::LinearUnconverged ||
        f.code == Code::NonlinearUnconverged || f.code == Code::EigenCoverageUnresolved)
        return 4;
    if (f.code == Code::ResourceExceeded)
        return 5;
    if (f.code == Code::Cancelled)
        return 130;
    return 2;
}
template <class Char>
int run(int argc, Char** argv, std::basic_string_view<Char> command,
        std::basic_string_view<Char> prepare, std::basic_string_view<Char> si,
        std::basic_string_view<Char> info) try {
    using View = std::basic_string_view<Char>;
    if (argc == 2 && View(argv[1]) == info) {
        auto result = uvlas::app::build_info();
        if (!result)
            return failure("--build-info", result.error());
        return std::puts(result->json.c_str()) < 0 || std::fflush(stdout) != 0 ? 1 : 0;
    }
    if (argc == 5 && View(argv[1]) == prepare && View(argv[3]) == si) {
        const auto result =
            uvlas::app::prepare(std::filesystem::path(argv[2]), std::filesystem::path(argv[4]));
        if (!result)
            return failure("prepare", result.error());
        return std::puts("Case preparation succeeded.") < 0 || std::fflush(stdout) != 0 ? 1 : 0;
    }
    if (argc != 3 || std::basic_string_view<Char>(argv[1]) != command) {
        std::fputs("usage: uvlas --build-info | uvlas si-catalog case.json | uvlas prepare "
                   "case.json --si-requirements "
                   "requirements.json\n",
                   stderr);
        return 2;
    }
    const auto input = uvlas::app::load_case(std::filesystem::path(argv[2]));
    if (!input)
        return failure("si-catalog", input.error());
    const auto bytes = uvlas::app::catalog(*input);
    if (!bytes)
        return failure("si-catalog", bytes.error());
#ifdef _WIN32
    if (_setmode(_fileno(stdout), _O_BINARY) == -1)
        return 1;
#endif
    if (std::fwrite(bytes->data(), 1, bytes->size(), stdout) != bytes->size() ||
        std::fflush(stdout) != 0)
        return 1;
    return 0;
} catch (const std::bad_alloc&) {
    return 5;
} catch (...) {
    return 2;
}
} // namespace
#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
    return run(argc, argv, std::wstring_view(L"si-catalog"), std::wstring_view(L"prepare"),
               std::wstring_view(L"--si-requirements"), std::wstring_view(L"--build-info"));
}
#else
int main(int argc, char** argv) {
    return run(argc, argv, std::string_view("si-catalog"), std::string_view("prepare"),
               std::string_view("--si-requirements"), std::string_view("--build-info"));
}
#endif
