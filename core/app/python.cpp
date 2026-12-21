#include "app/catalog.hpp"
#include "app/python_snapshot.hpp"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <variant>

namespace {
namespace py = pybind11;
using namespace uvlas;
struct Reply {
    std::variant<py::object, numeric::Failure> result;
};
template <class Function>
Reply invoke(Function work) {
    auto result = [&] {
        py::gil_scoped_release unlocked;
        return work();
    }();
    if (!result)
        return {result.error()};
    if constexpr (std::is_same_v<typename decltype(result)::value_type, std::string>) {
        return {py::bytes(*result)};
    } else {
        return {py::cast(std::move(*result))};
    }
}
} // namespace
PYBIND11_MODULE(uvlas, m) {
    py::class_<io::ReferenceInput>(m, "Case");
    py::class_<numeric::Failure>(m, "Failure")
        .def_property_readonly("code", [](const numeric::Failure& e) { return e.code; })
        .def_property_readonly(
            "operation", [](const numeric::Failure& e) { return std::string(e.operation.data()); });
    using Code = numeric::Code;
    py::enum_<Code>(m, "FailureCode")
        .value("InvalidInput", Code::InvalidInput)
        .value("Nonfinite", Code::Nonfinite)
        .value("Unsupported", Code::Unsupported)
        .value("ResourceExceeded", Code::ResourceExceeded)
        .value("Cancelled", Code::Cancelled)
        .value("StaleGeneration", Code::StaleGeneration)
        .value("PrecisionUnresolved", Code::PrecisionUnresolved)
        .value("PrecisionUnsupported", Code::PrecisionUnsupported);
    py::class_<Reply>(m, "Result")
        .def_property_readonly(
            "ok", [](const Reply& r) { return std::holds_alternative<py::object>(r.result); })
        .def_property_readonly("value",
                               [](const Reply& r) {
                                   if (const auto* value = std::get_if<py::object>(&r.result))
                                       return *value;
                                   throw py::value_error("No success value");
                               })
        .def_property_readonly("failure", [](const Reply& r) {
            if (const auto* f = std::get_if<numeric::Failure>(&r.result))
                return *f;
            throw py::value_error("No failure");
        });
    m.def(
        "case_from_dict",
        [](py::handle document, const std::optional<std::filesystem::path>& root) -> Reply {
            auto bytes = app::snapshot_dictionary(document);
            if (!bytes)
                return {bytes.error()};
            return invoke([&] {
                io::DocumentBudget budget{app::memory_bytes};
                std::optional<io::ReferenceIssue> issue;
                return io::ReferenceInput::memory(std::as_bytes(std::span{*bytes}), {1}, root,
                                                  app::acquisition, budget, {}, issue);
            });
        },
        py::arg("document"), py::arg("reference_root") = py::none());
    m.def(
        "load_case",
        [](const std::filesystem::path& path) {
            return invoke([&] { return app::load_case(path); });
        },
        py::arg("path"));
    m.def(
        "si_catalog",
        [](const io::ReferenceInput& input) { return invoke([&] { return app::catalog(input); }); },
        py::arg("case").none(false));
}
