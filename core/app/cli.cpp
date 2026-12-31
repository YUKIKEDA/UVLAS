#include "app/build_info.hpp"
#include "app/catalog.hpp"
#include "app/prepare.hpp"

#include <cstdio>
#include <limits>
#include <string_view>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
int failure(const char* command, const uvlas::numeric::Failure& f) {
    using uvlas::numeric::Code;
    std::fprintf(stderr, "%s: %s\n", command, f.operation.data());
    if (std::string_view(f.operation.data()) == "run.output")
        return 6;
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
        std::basic_string_view<Char> info, std::basic_string_view<Char> solve,
        std::basic_string_view<Char> age, std::basic_string_view<Char> rows,
        std::basic_string_view<Char> resume, std::basic_string_view<Char> case_key) try {
    using View = std::basic_string_view<Char>;
    if (argc == 2 && View(argv[1]) == info) {
        auto result = uvlas::app::build_info();
        if (!result)
            return failure("--build-info", result.error());
        return std::puts(result->json.c_str()) < 0 || std::fflush(stdout) != 0 ? 1 : 0;
    }
    const bool restarting = argc > 1 && View(argv[1]) == resume;
    const auto count = argc - (restarting ? 2 : 0);
    if ((count == 5 || count == 7 || count == 9) && (restarting || View(argv[1]) == solve)) {
        const Char* model = restarting ? nullptr : argv[2];
        const Char* requirements = nullptr;
        const Char* increment = nullptr;
        unsigned intervals = 0;
        for (int i = 3; i < argc; i += 2) {
            const View key(argv[i]);
            if (key == case_key && restarting && !model)
                model = argv[i + 1];
            else if (key == si && !requirements)
                requirements = argv[i + 1];
            else if (key == age && !increment)
                increment = argv[i + 1];
            else if (key == rows && !intervals) {
                for (auto c : View(argv[i + 1])) {
                    if (c < '0' || c > '9')
                        return 2;
                    const auto digit = static_cast<unsigned>(c - '0');
                    if (intervals > (std::numeric_limits<unsigned>::max() - digit) / 10)
                        return 2;
                    intervals = 10 * intervals + digit;
                }
                if (!intervals)
                    return 2;
            } else
                return 2;
        }
        if (!model || !requirements || (intervals && !increment))
            return 2;
        std::string seconds;
        if (increment)
            for (auto c : View(increment)) {
                if (static_cast<unsigned>(c) > 127 || seconds.size() >= 1024)
                    return 2;
                seconds.push_back(static_cast<char>(c));
            }
        const std::filesystem::path selected(argv[2]);
        auto answer = uvlas::app::run_static(
            std::filesystem::path(model), std::filesystem::path(requirements),
            increment ? std::optional<std::string_view>(seconds) : std::nullopt,
            intervals ? intervals : 1, {}, restarting ? &selected : nullptr);
        if (!answer)
            return failure(restarting ? "resume" : "run", answer.error());
#ifdef _WIN32
        if (_setmode(_fileno(stdout), _O_BINARY) == -1)
            return 1;
#endif
        return std::fwrite(answer->data(), 1, answer->size(), stdout) == answer->size() &&
                       std::fflush(stdout) == 0
                   ? 0
                   : 1;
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
                   "requirements.json | uvlas run case.json --si-requirements requirements.json "
                   "[--wake-age-step-seconds S [--wake-age-intervals N]] | uvlas resume checkpoint "
                   "--case case.json "
                   "--si-requirements requirements.json [--wake-age-step-seconds S "
                   "[--wake-age-intervals N]]\n",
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
               std::wstring_view(L"--si-requirements"), std::wstring_view(L"--build-info"),
               std::wstring_view(L"run"), std::wstring_view(L"--wake-age-step-seconds"),
               std::wstring_view(L"--wake-age-intervals"), std::wstring_view(L"resume"),
               std::wstring_view(L"--case"));
}
#else
int main(int argc, char** argv) {
    return run(argc, argv, std::string_view("si-catalog"), std::string_view("prepare"),
               std::string_view("--si-requirements"), std::string_view("--build-info"),
               std::string_view("run"), std::string_view("--wake-age-step-seconds"),
               std::string_view("--wake-age-intervals"), std::string_view("resume"),
               std::string_view("--case"));
}
#endif
