#include "static.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <initializer_list>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace uvlas {
namespace {
using Json = nlohmann::json;
namespace fs = std::filesystem;

Json document(const fs::path& path, const char* label) {
    constexpr std::size_t limit = std::size_t{64} * 1024;
    if (!fs::is_regular_file(path))
        throw std::invalid_argument(std::string(label) + " must be a regular file");
    std::ifstream file(path, std::ios::binary);
    std::string bytes(limit + 1, '\0');
    file.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (file.bad() || (file.fail() && !file.eof()))
        throw std::invalid_argument(std::string("cannot read ") + label);
    bytes.resize(static_cast<std::size_t>(file.gcount()));
    if (bytes.size() > limit || bytes.find('\0') != std::string::npos)
        throw std::invalid_argument(std::string(label) + " exceeds 64 KiB or contains NUL");

    // Both schemas consist exclusively of the root and scalar-valued child objects.
    // Detect duplicate decoded keys before the DOM can overwrite them.
    std::vector<std::set<std::string>> keys;
    auto check = [&](int depth, Json::parse_event_t event, const Json& value) {
        using Event = Json::parse_event_t;
        if (event == Event::array_start || (event == Event::object_start && depth > 1))
            throw std::invalid_argument(std::string(label) + " has invalid nesting");
        if (event == Event::object_start)
            keys.emplace_back();
        if (event == Event::key && !keys.back().insert(value.get<std::string>()).second)
            throw std::invalid_argument(std::string(label) + " contains a duplicate key");
        if (event == Event::object_end)
            keys.pop_back();
        return true;
    };
    try {
        return Json::parse(bytes, check);
    } catch (const Json::exception&) {
        throw std::invalid_argument(std::string("invalid JSON in ") + label);
    }
}

void fields(const Json& obj, const char* group, std::initializer_list<const char*> names) {
    if (!obj.is_object())
        throw std::invalid_argument(std::string(group) + " must be an object");
    for (const char* key : names)
        if (!obj.contains(key))
            throw std::invalid_argument(std::string(group) + " missing " + key);
    if (names.size() != obj.size())
        throw std::invalid_argument(std::string(group) + " contains an unknown key");
}

void literal(const Json& obj, const char* key, const char* expected) {
    if (obj.at(key) != expected)
        throw std::invalid_argument(std::string(key) + " must be " + expected);
}

double number(const Json& obj, const char* key) {
    const auto& value = obj.at(key);
    if (!value.is_number() || !std::isfinite(value.get<double>()))
        throw std::invalid_argument(std::string(key) + " must be a finite number");
    return value.get<double>();
}

double positive(const Json& obj, const char* key) {
    const double x = number(obj, key);
    if (x <= 0)
        throw std::invalid_argument(std::string(key) + " must be positive");
    return x;
}

int count(const Json& obj, const char* key, int limit) {
    const auto& value = obj.at(key);
    if (!value.is_number_unsigned() || value == 0 ||
        value.get<std::uint64_t>() > static_cast<std::uint64_t>(limit))
        throw std::invalid_argument(std::string(key) + " is outside the supported integer range");
    return value.get<int>();
}

fs::path resolve(const fs::path& original, const Json& value) {
    if (!value.is_string())
        throw std::invalid_argument("si_requirements must be a relative path");
    auto name = value.get<std::string>();
    std::replace(name.begin(), name.end(), '\\', '/');
    if (name.empty() || name.find('\0') != std::string::npos || name.find(':') != std::string::npos)
        throw std::invalid_argument("invalid si_requirements path");
    const fs::path relative{std::u8string(name.begin(), name.end())};
    if (relative.has_root_path() ||
        std::find(relative.begin(), relative.end(), "..") != relative.end())
        throw std::invalid_argument("si_requirements must stay inside the Case directory");
    const auto base = fs::canonical(fs::absolute(original).parent_path());
    const auto target = fs::canonical(base / relative);
    const auto local = target.lexically_relative(base);
    if (local.empty() || *local.begin() == "..")
        throw std::invalid_argument("si_requirements resolves outside the Case directory");
    return target;
}

void tolerance(const Json& si, const char* key, const char* unit, double& limit) {
    const auto& row = si.at(key);
    fields(row, key, {"unit", "scale", "absolute", "relative"});
    literal(row, "unit", unit);
    const double absolute = number(row, "absolute");
    const double relative = number(row, "relative");
    const double scaled = positive(row, "scale") * relative;
    limit = absolute + scaled;
    if (!std::isfinite(limit) || absolute < 0 || relative < 0 || limit <= 0 ||
        (relative > 0 && scaled == 0))
        throw std::invalid_argument(std::string("invalid tolerances for ") + key);
}
} // namespace

Case read_case(const fs::path& path) {
    try {
        const auto root = document(path, "Case");
        fields(root, "Case",
               {"schema", "units", "axes", "support", "observation", "plate", "aero", "order",
                "iterations", "si_requirements"});
        literal(root, "schema", "uvlas.static-plate/1");
        const auto& units = root.at("units");
        fields(units, "units", {"length", "mass", "time", "angle"});
        literal(units, "length", "m");
        literal(units, "mass", "kg");
        literal(units, "time", "s");
        literal(units, "angle", "deg");
        const auto& axes = root.at("axes");
        fields(axes, "axes", {"chord", "span", "normal"});
        literal(axes, "chord", "+x");
        literal(axes, "span", "+y");
        literal(axes, "normal", "+z");
        literal(root, "support", "clamped_y0");
        literal(root, "observation", "tip_midchord_midsurface");

        Case input{};
        const auto& p = root.at("plate");
        fields(p, "plate",
               {"nx", "ny", "chord", "span", "thickness", "young", "poisson", "density"});
        constexpr int max_elements = 4096;
        const int nx = count(p, "nx", max_elements);
        input.plate = {nx,
                       count(p, "ny", max_elements / nx),
                       positive(p, "chord"),
                       positive(p, "span"),
                       positive(p, "thickness"),
                       positive(p, "young"),
                       number(p, "poisson"),
                       positive(p, "density")};
        if (!(input.plate.poisson > -1 && input.plate.poisson < 0.5))
            throw std::invalid_argument("poisson must lie strictly between -1 and 0.5");

        const auto& a = root.at("aero");
        fields(a, "aero",
               {"nx", "ny", "speed", "angle", "density", "wake", "edge_velocity", "spacing"});
        constexpr int max_panels = 5000;
        input.ax = count(a, "nx", max_panels);
        input.ay = count(a, "ny", max_panels / input.ax);
        input.speed = positive(a, "speed");
        input.angle = number(a, "angle") * (std::numbers::pi / 180);
        input.rho = positive(a, "density");
        input.wake = positive(a, "wake");
        input.induced = a.at("edge_velocity") == "induced";
        if (!input.induced)
            literal(a, "edge_velocity", "prescribed");
        input.cosine = a.at("spacing") == "cosine";
        if (!input.cosine)
            literal(a, "spacing", "uniform");
        input.order = count(root, "order", 6);
        if (input.order < 5)
            throw std::invalid_argument("order must be 5 or 6");
        input.iterations = count(root, "iterations", 10000);

        const auto si = document(resolve(path, root.at("si_requirements")), "SI requirements");
        fields(si, "SI requirements", {"schema", "force", "speed", "displacement"});
        literal(si, "schema", "uvlas.static-tolerances/1");
        tolerance(si, "force", "N", input.force_limit);
        tolerance(si, "speed", "m/s", input.speed_limit);
        tolerance(si, "displacement", "m", input.displacement_limit);
        return input;
    } catch (const fs::filesystem_error&) {
        throw std::invalid_argument("cannot resolve Case or si_requirements file");
    }
}
} // namespace uvlas
