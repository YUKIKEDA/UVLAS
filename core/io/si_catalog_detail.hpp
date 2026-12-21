#pragma once
#include <string_view>

namespace uvlas::io::catalog_detail {
inline constexpr std::string_view digits = "0123456789abcdef";
// RFC 6901 escaping belongs to the original key, before concatenating
// array indices. Existing pointer separators must remain literal slashes.
template <class Put>
void segment(std::string_view key, const Put& put) {
    put('/');
    for (const char c : key) {
        if (c == '~' || c == '/') {
            put('~');
            put(c == '~' ? '0' : '1');
        } else
            put(c);
    }
}
// The catalog contains canonical pointers. Escape JSON syntax only.
template <class Put>
void quote(std::string_view text, const Put& put) {
    put('"');
    for (const char c : text) {
        const auto b = static_cast<unsigned char>(c);
        if (b < 0x20) {
            put('\\');
            put('u');
            put('0');
            put('0');
            put(digits[b >> 4]);
            put(digits[b & 15U]);
        } else {
            if (c == '"' || c == '\\')
                put('\\');
            put(c);
        }
    }
    put('"');
}
} // namespace uvlas::io::catalog_detail
