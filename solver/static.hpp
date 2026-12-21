#pragma once
#include "types.hpp"

#include <filesystem>
#include <string>
namespace uvlas {
struct Report {
    int code;
    std::string json;
};
Report run(const std::filesystem::path& path, bool cancel);
struct Case {
    Plate plate;
    int ax, ay, order, iterations;
    double speed, angle, rho, wake, force_limit, speed_limit, displacement_limit;
    bool induced;
    bool cosine{};
};
Case read_case(const std::filesystem::path& path);
} // namespace uvlas
