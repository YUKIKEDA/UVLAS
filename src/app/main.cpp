#include "inspect_result.hpp"
#include "si_catalog_preview.hpp"
#include "standalone_resume.hpp"
#include "uvlas/core/build_info.hpp"
#include "validate_case.hpp"

#include <filesystem>
#include <iostream>
#include <string_view>

namespace {

constexpr std::string_view usage =
    "Usage: uvlas --help | --version | --build-info\n"
    "       uvlas validate case.json\n"
    "       uvlas prepare case.json --si-requirements requirements.json\n"
    "       uvlas run case.json --si-requirements requirements.json\n"
    "       uvlas resume checkpoint-dir --case case.json --si-requirements requirements.json\n"
    "       uvlas si-catalog case.json\n"
    "       uvlas inspect result-dir [--provenance | --resolved-case]\n";

int run(int argc, std::filesystem::path::value_type* argv[]) {
    if (argc < 2) {
        std::cerr << "Expected exactly one option.\n" << usage;
        return 2;
    }

    const auto argument = std::filesystem::path{argv[1]}.u8string();
    const std::string_view option{reinterpret_cast<const char*>(argument.data()), argument.size()};
    if (option == "validate" || option == "si-catalog") {
        if (argc != 3) {
            std::cerr << "Expected one case path.\n" << usage;
            return 2;
        }
        const auto path = std::filesystem::path{argv[2]};
        return option == "validate" ? uvlas::app::validate_case(path)
                                    : uvlas::app::print_si_catalog(path);
    }
    if (option == "resume" || option == "run" || option == "prepare") {
        const auto value = [](const std::filesystem::path& path) {
            return !path.empty() && path != "--case" && path != "--si-requirements";
        };
        if (option != "resume") {
            if (argc != 5 || std::filesystem::path{argv[3]} != "--si-requirements" ||
                !value(argv[2]) || !value(argv[4])) {
                std::cerr << "Expected one Case path and --si-requirements.\n" << usage;
                return 2;
            }
            return option == "prepare" ? uvlas::app::prepare_static(argv[2], argv[4])
                                       : uvlas::app::run_static(argv[2], argv[4]);
        }
        if (argc != 7 || std::filesystem::path{argv[3]} != "--case" ||
            std::filesystem::path{argv[5]} != "--si-requirements" || !value(argv[2]) ||
            !value(argv[4]) || !value(argv[6])) {
            std::cerr << "Expected a checkpoint directory, --case and --si-requirements.\n"
                      << usage;
            return 2;
        }
        return uvlas::app::resume(argv[2], argv[4], argv[6]);
    }
    if (option == "inspect") {
        using uvlas::app::InspectionOutput;
        const auto directory = argc >= 3 ? std::filesystem::path{argv[2]} : std::filesystem::path{};
        const auto selector = argc == 4 ? std::filesystem::path{argv[3]} : std::filesystem::path{};
        if ((argc != 3 && argc != 4) || directory.empty() || directory == "--provenance" ||
            directory == "--resolved-case" ||
            (argc == 4 && selector != "--provenance" && selector != "--resolved-case")) {
            std::cerr << "Expected one result directory.\n" << usage;
            return 2;
        }
        const auto output = selector == "--provenance"      ? InspectionOutput::Provenance
                            : selector == "--resolved-case" ? InspectionOutput::ResolvedCase
                                                            : InspectionOutput::Status;
        return uvlas::app::inspect_result(directory, output);
    }
    if (argc != 2) {
        std::cerr << "Expected exactly one option.\n" << usage;
        return 2;
    }
    if (option == "--help") {
        std::cout << usage;
        return 0;
    }
    if (option == "--version") {
        const auto info = uvlas::build_info();
        std::cout << "UVLAS " << info.version << '\n'
                  << "Compiler: " << info.compiler << '\n'
                  << "Platform: " << info.platform << '\n'
                  << "Configuration: " << info.configuration << '\n'
                  << "Instruction set: " << info.instruction_set << '\n';
        return 0;
    }

    if (option == "--build-info") {
        std::cout << uvlas::build_info_json();
        return 0;
    }

    std::cerr << "Unknown option: " << option << '\n' << usage;
    return 2;
}

} // namespace

// No exception leaves the process: an unexpected one ends it with exit code 1.
#if defined(_WIN32)
int wmain(int argc, wchar_t* argv[]) {
#else
int main(int argc, char* argv[]) {
#endif
    try {
        return run(argc, argv);
    } catch (...) {
        return 1;
    }
}
