#include "app/build_info.hpp"
#include "app/catalog.hpp"
#include "app/prepare.hpp"
#include "app/python_snapshot.hpp"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include <limits>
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
        const py::gil_scoped_release unlocked;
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
// Keep call/type mismatches as TypeError, but once a path is supplied,
// report conversion failures as a Result before entering any product code.
template <class Function>
Reply with_path(py::handle item, Function run) {
    auto path = py::reinterpret_steal<py::object>(PyOS_FSPath(item.ptr()));
    if (!path) {
        if (PyErr_ExceptionMatches(PyExc_TypeError))
            throw py::error_already_set();
        const auto code = PyErr_ExceptionMatches(PyExc_MemoryError)
                              ? numeric::Code::ResourceExceeded
                              : numeric::Code::InvalidInput;
        PyErr_Clear();
        return {numeric::Failure(code, "python.path")};
    }
    std::filesystem::path native;
    try {
        native = py::cast<std::filesystem::path>(path);
    } catch (const std::bad_alloc&) {
        return {numeric::Failure(numeric::Code::ResourceExceeded, "python.path")};
    } catch (const py::cast_error&) {
        return {numeric::Failure(numeric::Code::InvalidInput, "python.path")};
    }
    return run(native);
}
template <class Source>
Reply execute(const Source& source, const std::filesystem::path& si, py::handle age,
              py::handle count, const std::filesystem::path* resume = nullptr) {
    if (!PyLong_CheckExact(count.ptr()))
        return {numeric::Failure(numeric::Code::InvalidInput, "run.wake_age_intervals")};
    const auto intervals = PyLong_AsUnsignedLongLong(count.ptr());
    if (PyErr_Occurred() || intervals == 0 || intervals > std::numeric_limits<unsigned>::max()) {
        PyErr_Clear();
        return {numeric::Failure(numeric::Code::InvalidInput, "run.wake_age_intervals")};
    }
    const auto seconds = app::snapshot_wake_step(age);
    if (!seconds)
        return {seconds.error()};
    return invoke([&] {
        return app::run_static(source, si, *seconds, static_cast<unsigned>(intervals), {}, resume);
    });
}
} // namespace
PYBIND11_MODULE(uvlas, m) {
    static_cast<void>(py::class_<io::CheckedCase>(m, "Case"));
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
        [](py::handle document, py::handle reference_root) -> Reply {
            const auto capture = [&](const std::optional<std::filesystem::path>& root) -> Reply {
                auto bytes = app::snapshot_dictionary(document);
                if (!bytes)
                    return {bytes.error()};
                return invoke([&] {
                    io::DocumentBudget budget{app::memory_bytes};
                    std::optional<io::ReferenceIssue> issue;
                    return app::capture(io::ReferenceInput::memory(std::as_bytes(std::span{*bytes}),
                                                                   {1}, root, app::acquisition,
                                                                   budget, {}, issue),
                                        budget, {}, issue);
                });
            };
            if (reference_root.is_none())
                return capture(std::nullopt);
            return with_path(reference_root, capture);
        },
        py::arg("document"), py::arg("reference_root") = py::none());
    m.def(
        "load_case",
        [](py::handle path) {
            return with_path(path, [](const auto& input) {
                return invoke([&] { return app::load_case(input); });
            });
        },
        py::arg("path"));
    m.def(
        "si_catalog",
        [](const io::CheckedCase& input) { return invoke([&] { return app::catalog(input); }); },
        py::arg("case").none(false));

    m.def(
        "prepare",
        [](const io::CheckedCase& source, py::handle si) {
            return with_path(si, [&](const auto& requirements) {
                return invoke([&] { return app::prepare(source, requirements); });
            });
        },
        py::arg("case").none(false), py::kw_only(), py::arg("si_requirements"));
    m.def(
        "prepare",
        [](py::handle path, py::handle si) {
            return with_path(path, [&](const auto& input) {
                return with_path(si, [&](const auto& requirements) {
                    return invoke([&] { return app::prepare(input, requirements); });
                });
            });
        },
        py::arg("path"), py::kw_only(), py::arg("si_requirements"));
    m.def(
        "resume",
        [](py::handle checkpoint, py::handle path, py::handle si) {
            return with_path(checkpoint, [&](const auto& selected) {
                return with_path(path, [&](const auto& input) {
                    return with_path(si, [&](const auto& requirements) {
                        return invoke([&] {
                            return app::run_static(input, requirements, std::nullopt, 1, {},
                                                   &selected);
                        });
                    });
                });
            });
        },
        py::arg("checkpoint"), py::kw_only(), py::arg("case"), py::arg("si_requirements"));
    m.def(
        "resume",
        [](py::handle checkpoint, py::handle path, py::handle si, py::handle age,
           py::handle count) {
            return with_path(checkpoint, [&](const auto& selected) {
                return with_path(path, [&](const auto& input) {
                    return with_path(si, [&](const auto& requirements) {
                        return execute(input, requirements, age, count, &selected);
                    });
                });
            });
        },
        py::arg("checkpoint"), py::kw_only(), py::arg("case"), py::arg("si_requirements"),
        py::arg("wake_age_step_seconds"), py::arg("wake_age_intervals") = 1);
    m.def(
        "run",
        [](const io::CheckedCase& source, py::handle si) {
            return with_path(si, [&](const auto& requirements) {
                return invoke(
                    [&] { return app::run_static(source, requirements, std::nullopt, 1); });
            });
        },
        py::arg("case").none(false), py::kw_only(), py::arg("si_requirements"));
    m.def(
        "run",
        [](py::handle path, py::handle si) {
            return with_path(path, [&](const auto& input) {
                return with_path(si, [&](const auto& requirements) {
                    return invoke(
                        [&] { return app::run_static(input, requirements, std::nullopt, 1); });
                });
            });
        },
        py::arg("path"), py::kw_only(), py::arg("si_requirements"));
    m.def(
        "run",
        [](const io::CheckedCase& source, py::handle si, py::handle age, py::handle count) {
            return with_path(si, [&](const auto& requirements) {
                return execute(source, requirements, age, count);
            });
        },
        py::arg("case").none(false), py::kw_only(), py::arg("si_requirements"),
        py::arg("wake_age_step_seconds"), py::arg("wake_age_intervals") = 1);
    m.def(
        "run",
        [](py::handle path, py::handle si, py::handle age, py::handle count) {
            return with_path(path, [&](const auto& input) {
                return with_path(si, [&](const auto& requirements) {
                    return execute(input, requirements, age, count);
                });
            });
        },
        py::arg("path"), py::kw_only(), py::arg("si_requirements"),
        py::arg("wake_age_step_seconds"), py::arg("wake_age_intervals") = 1);
}
