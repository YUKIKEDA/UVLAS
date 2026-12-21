#include "app/catalog.hpp"

#include <cstdio>
#include <string_view>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {
int failure(const uvlas::numeric::Failure& f) {
    using uvlas::numeric::Code;
    std::fprintf(stderr, "si-catalog: %s\n", f.operation.data());
    if (f.code == Code::ResourceExceeded)
        return 5;
    if (f.code == Code::Cancelled)
        return 130;
    return 2;
}
template <class Char>
int run(int argc, Char** argv, std::basic_string_view<Char> command) try {
    if (argc != 3 || std::basic_string_view<Char>(argv[1]) != command) {
        std::fputs("usage: uvlas si-catalog case.json\n", stderr);
        return 2;
    }
    const auto input = uvlas::app::load_case(std::filesystem::path(argv[2]));
    if (!input)
        return failure(input.error());
    const auto bytes = uvlas::app::catalog(*input);
    if (!bytes)
        return failure(bytes.error());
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
    return run(argc, argv, std::wstring_view(L"si-catalog"));
}
#else
int main(int argc, char** argv) {
    return run(argc, argv, std::string_view("si-catalog"));
}
#endif
