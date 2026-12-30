#pragma once
#include <memory>
namespace r05 {
template <class T>
auto owned(std::size_t n) {
    auto p = std::make_unique<T[]>(n);
    vector_bytes(sizeof(T) * n);
    return p;
}
} // namespace r05
