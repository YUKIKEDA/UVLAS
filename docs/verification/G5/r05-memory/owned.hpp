#pragma once
#include "numeric/owned_array.hpp"
namespace r05 {
template <class T>
auto owned(std::size_t n) {
    auto p = uvlas::numeric::owned_array<T>(n);
    vector_bytes(sizeof(T) * n);
    return p;
}
} // namespace r05
