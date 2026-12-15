#include "inspect_result.hpp"
#include "si_catalog_preview.hpp"
#include "standalone_resume.hpp"
#include "uvlas/core/build_info.hpp"
#include "validate_case.hpp"

#include <atomic>
#include <chrono>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <stop_token>
#include <string_view>
#include <thread>

#if defined(_WIN32)
#include <windows.h>
#elif defined(__linux__)
#include <signal.h>
#endif

namespace {

// A CLI process runs exactly one command. Never enter the stop machinery
// (locks and consumer callbacks) from an asynchronous signal handler.
constinit std::atomic_flag interrupted{};

#if defined(_WIN32)
bool console_handler_installed = false;
BOOL WINAPI handle_interrupt(DWORD event) noexcept {
    if (event != CTRL_C_EVENT && event != CTRL_BREAK_EVENT)
        return FALSE;
    interrupted.test_and_set(std::memory_order_relaxed);
    return TRUE;
}
#elif defined(__linux__)
struct sigaction previous_action{};
extern "C" void handle_interrupt(int) noexcept {
    interrupted.test_and_set(std::memory_order_relaxed);
}
#endif

bool install_interrupt_handler() noexcept {
#if defined(_WIN32)
    // A GUI host can start the CLI with redirected streams and no console.
    if (GetConsoleCP() == 0)
        return true;
    console_handler_installed = SetConsoleCtrlHandler(handle_interrupt, TRUE) != FALSE;
    return console_handler_installed;
#elif defined(__linux__)
    if (sigaction(SIGINT, nullptr, &previous_action) != 0)
        return false;
    if (previous_action.sa_handler == SIG_IGN)
        return true; // Preserve a launching shell's background-job policy.
    struct sigaction action{};
    action.sa_handler = handle_interrupt;
    action.sa_flags = SA_RESTART;
    return sigemptyset(&action.sa_mask) == 0 && sigaction(SIGINT, &action, nullptr) == 0;
#else
    return true;
#endif
}

// Read-only commands may stream a large document to a pipe. Do not leave
// our non-terminating handler installed once the read is complete.
bool finish_read() {
#if defined(_WIN32)
    if (console_handler_installed && !SetConsoleCtrlHandler(handle_interrupt, FALSE))
        throw std::runtime_error("Cannot restore console control handler");
#elif defined(__linux__)
    if (previous_action.sa_handler != SIG_IGN && sigaction(SIGINT, &previous_action, nullptr) != 0)
        throw std::runtime_error("Cannot restore SIGINT handler");
#endif
    return interrupted.test(std::memory_order_relaxed);
}

template <class Command>
int interruptible(Command command) {
    if (!install_interrupt_handler()) {
        std::cerr << "Could not install the interrupt handler.\n";
        return 1;
    }
    // Calculation commands keep the handler through process exit. The
    // handler never touches the monitor or the stop source, even on return.
    // NOLINTNEXTLINE(misc-const-correctness): MSVC request_stop() is non-const.
    std::stop_source cancellation;
    const std::jthread monitor([&cancellation](const std::stop_token& done) {
        while (!done.stop_requested()) {
            if (interrupted.test(std::memory_order_relaxed)) {
                cancellation.request_stop();
                return;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds{2});
        }
    });
    return command(cancellation.get_token());
}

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
        return interruptible([&](const std::stop_token& stop) {
            const uvlas::app::CliReadControl control{stop, finish_read};
            return option == "validate" ? uvlas::app::validate_case(path, control)
                                        : uvlas::app::print_si_catalog(
                                              path, uvlas::app::si_host_output_bytes, control);
        });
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
            return interruptible([&](const std::stop_token& stop) {
                return option == "prepare"
                           ? uvlas::app::prepare_static(argv[2], argv[4], stop, interrupted)
                           : uvlas::app::run_static(argv[2], argv[4], stop, &interrupted);
            });
        }
        if (argc != 7 || std::filesystem::path{argv[3]} != "--case" ||
            std::filesystem::path{argv[5]} != "--si-requirements" || !value(argv[2]) ||
            !value(argv[4]) || !value(argv[6])) {
            std::cerr << "Expected a checkpoint directory, --case and --si-requirements.\n"
                      << usage;
            return 2;
        }
        return interruptible([&](const std::stop_token& stop) {
            return uvlas::app::resume(argv[2], argv[4], argv[6], stop, &interrupted);
        });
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
        return interruptible([&](const std::stop_token& stop) {
            return uvlas::app::inspect_result(directory, output, {stop, finish_read});
        });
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
