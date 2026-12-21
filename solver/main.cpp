#include "static.hpp"

#include <iostream>
#include <string_view>

#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
    constexpr std::wstring_view command = L"run", option = L"--cancel";
#else
int main(int argc, char** argv) {
    constexpr std::string_view command = "run", option = "--cancel";
#endif
    if ((argc != 3 && argc != 4) || argv[1] != command || argv[2] == option ||
        (argc == 4 && argv[3] != option)) {
        std::cout
            << R"({"status":"invalid_input","code":2,"message":"usage: uvlas run case.json [--cancel]"})"
            << '\n';
        return 2;
    }
    try {
        const auto report = uvlas::run(std::filesystem::path(argv[2]), argc == 4);
        std::cout << report.json << '\n';
        return report.code;
    } catch (const std::bad_alloc&) {
        std::cout << R"({"status":"internal_error","code":5,"message":"allocation failed"})"
                  << '\n';
        return 5;
    } catch (...) {
        std::cout << R"({"status":"internal_error","code":5,"message":"internal solver error"})"
                  << '\n';
        return 5;
    }
}
