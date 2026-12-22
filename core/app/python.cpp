#include "app/build_info.hpp"
#include "app/catalog.hpp"
#include "app/prepare.hpp"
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
    if constexpr (std::is_void_v<typename decltype(result)::value_type>) {
        return {py::none()};
    } else if constexpr (std::is_same_v<typename decltype(result)::value_type, std::string>) {
        return {py::bytes(*result)};
    } else {
        return {py::cast(std::move(*result))};
    }
}
template <class Source>
Reply execute(const Source& source, const std::filesystem::path& si, py::handle age) {
    if (!PyUnicode_CheckExact(age.ptr()) && !PyFloat_CheckExact(age.ptr()) &&
        !PyLong_CheckExact(age.ptr()))
        return {numeric::Failure(numeric::Code::InvalidInput, "run.wake_age_step_seconds")};
    const auto seconds = py::str(age).cast<std::string>();
    return invoke([&] { return app::run_static(source, si, seconds); });
}
} // namespace
PYBIND11_MODULE(uvlas, m) {
    py::class_<io::CheckedCase>(m, "Case");
    py::class_<numeric::Failure>(m, "Failure")
        .def_property_readonly("code", [](const numeric::Failure& e) { return e.code; })
        .def_property_readonly(
            "operation", [](const numeric::Failure& e) { return std::string(e.operation.data()); });
    using Code = numeric::Code;
    py::enum_<Code>(m, "FailureCode")
        .value("InvalidInput", Code::InvalidInput)
        .value("Unsupported", Code::Unsupported)
        .value("GeometryInvalid", Code::GeometryInvalid)
        .value("RankUnresolved", Code::RankUnresolved)
        .value("ChartSingular", Code::ChartSingular)
        .value("Nonfinite", Code::Nonfinite)
        .value("FactorizationFailed", Code::FactorizationFailed)
        .value("LinearUnconverged", Code::LinearUnconverged)
        .value("NonlinearUnconverged", Code::NonlinearUnconverged)
        .value("EigenCoverageUnresolved", Code::EigenCoverageUnresolved)
        .value("PrecisionUnsupported", Code::PrecisionUnsupported)
        .value("PrecisionUnresolved", Code::PrecisionUnresolved)
        .value("ResourceExceeded", Code::ResourceExceeded)
        .value("Cancelled", Code::Cancelled)
        .value("StaleGeneration", Code::StaleGeneration)
        .value("CheckpointCorrupt", Code::CheckpointCorrupt)
        .value("CheckpointIncompatible", Code::CheckpointIncompatible);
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
    m.def("build_info", [] {
        return invoke([]() -> numeric::Result<std::string> {
            auto result = app::build_info();
            if (!result)
                return std::unexpected(result.error());
            return std::move(result->json);
        });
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
                return app::capture(io::ReferenceInput::memory(std::as_bytes(std::span{*bytes}),
                                                               {1}, root, app::acquisition, budget,
                                                               {}, issue),
                                    budget, {}, issue);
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
        [](const io::CheckedCase& input) { return invoke([&] { return app::catalog(input); }); },
        py::arg("case").none(false));

    m.def(
        "prepare",
        [](const io::CheckedCase& source, const std::filesystem::path& si) {
            return invoke([&] { return app::prepare(source.input(), si); });
        },
        py::arg("case").none(false), py::kw_only(), py::arg("si_requirements"));
    m.def(
        "prepare",
        [](const std::filesystem::path& path, const std::filesystem::path& si) {
            return invoke([&] { return app::prepare(path, si); });
        },
        py::arg("path"), py::kw_only(), py::arg("si_requirements"));
    m.def(
        "run",
        [](const io::CheckedCase& source, const std::filesystem::path& si, py::handle age) {
            return execute(source.input(), si, age);
        },
        py::arg("case").none(false), py::kw_only(), py::arg("si_requirements"),
        py::arg("wake_age_step_seconds"));
    m.def("run", &execute<std::filesystem::path>, py::arg("path"), py::kw_only(),
          py::arg("si_requirements"), py::arg("wake_age_step_seconds"));
}
