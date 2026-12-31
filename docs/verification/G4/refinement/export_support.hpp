#pragma once
#include "app/build_info.hpp"
#include "app/catalog.hpp"
#include "app/flutter_archive.hpp"
#include "io/flutter_loads.hpp"

#include <nlohmann/json.hpp>

#include <array>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>
namespace fs = std::filesystem;
using namespace uvlas;
using J = nlohmann::json;
template <class T>
T take(numeric::Result<T>&& x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
inline J channel(const io::LoadChannel& value) {
    const auto bounds = [](const io::LoadInterval& x) {
        return J::array({x.lower.str(), x.upper.str()});
    };
    J result;
    if (value.mac)
        result["mac"] = bounds(*value.mac);
    if (value.transfer) {
        result["real"] = bounds(value.transfer->real);
        result["imag"] = bounds(value.transfer->imag);
    }
    return result;
}
