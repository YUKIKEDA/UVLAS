// Test module only. Exercise the actual CheckedCase owned by uvlas.Case
// without publishing an unqualified resume API or accepting caller hashes.
#include "app/catalog.hpp"
#include "io/checkpoint_directory.hpp"

#include <pybind11/pybind11.h>

namespace py = pybind11;
PYBIND11_MODULE(_restart_probe, m) {
    using namespace uvlas;
    namespace disk = io::checkpoint_detail;
    m.def("read", [](const io::CheckedCase& source) -> py::object {
        constexpr disk::RestartLimits limits{
            4096,
            4096,
            64,
            {{app::acquisition.input, 1ULL << 26, 16, 8, 100000, 1000000},
             128,
             10,
             1000000,
             1000000}};
        io::Fingerprints expected{};
        for (std::size_t i = 0; i < expected.size(); ++i)
            expected[i].fill(static_cast<unsigned char>(i + 1));
        std::optional<disk::RestartIssue> issue;
        auto loaded = disk::acquire_case(source.input(), expected, limits, issue);
        if (!loaded)
            return py::cast(loaded.error().code);
        const auto& chunks = loaded->directory.chunks;
        if (chunks.size() != 1 || chunks.front().name != "sample")
            throw py::value_error("Wrong checkpoint fixture");
        const auto& payload = chunks.front().bytes;
        return py::bytes(reinterpret_cast<const char*>(payload.data()), payload.size());
    });
}
