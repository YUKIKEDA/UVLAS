#include "standalone_resume.hpp"
#include "static_resume_build.hpp"

#include <pybind11/pybind11.h>

#include <stdexcept>

// A separate, test-only module in the same image as the unmodified _uvlas.
// The receiving process imports only the production module.
PYBIND11_MODULE(_uvlas_fixture, module) {
    module.def("save_initial", [] {
        if (!uvlas::test::initial_resume_build_known())
            throw std::runtime_error(uvlas::test::initial_resume_build_error);
        const auto saved =
            uvlas::app::save_initial_flat_case("checkpoint-7", "case.json", "requests.json");
        if (!saved)
            throw std::runtime_error(uvlas::app::resume_diagnostic(saved.error()));
    });
}
