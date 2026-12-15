#include "standalone_resume.hpp"
#include "static_resume_build.hpp"

#include <filesystem>
#include <iostream>

// The original entry point has only been renamed in this test image. Both
// processes must run the very same image to qualify the saved runtime record.
using PathChar = std::filesystem::path::value_type;
int uvlas_original_main(int argc, PathChar* argv[]);

#if defined(_WIN32)
int wmain(int argc, wchar_t* argv[]) {
#else
int main(int argc, char* argv[]) {
#endif
    if (argc != 2 || std::filesystem::path{argv[1]} != "fixture-initial-system")
        return uvlas_original_main(argc, argv);
    if (!uvlas::test::initial_resume_build_known()) {
        std::cerr << uvlas::test::initial_resume_build_error << '\n';
        return 1;
    }
    const auto saved =
        uvlas::app::save_initial_flat_case("checkpoint-7", "case.json", "requests.json");
    if (!saved) {
        std::cerr << uvlas::app::resume_diagnostic(saved.error()) << '\n';
        return 1;
    }
    return 0;
}
