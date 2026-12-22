#include "app/python_snapshot.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <string_view>

namespace uvlas::app {
namespace {
using numeric::Code;
using Integer = boost::multiprecision::cpp_int;
using Text = std::string_view;
namespace py = pybind11;

// Match the file reader admission before materializing a Python document.
constexpr std::size_t source_limit = 8ULL << 20, node_limit = 256ULL << 10, string_limit = 65536,
                      number_limit = 1024;
void require(bool condition) {
    if (!condition)
        throw Code::InvalidInput;
}
void admit(bool condition) {
    if (!condition)
        throw Code::ResourceExceeded;
}
[[noreturn]] void python_failure() {
    const bool allocation = PyErr_ExceptionMatches(PyExc_MemoryError) != 0;
    PyErr_Clear();
    throw allocation ? Code::ResourceExceeded : Code::InvalidInput;
}
py::object own(PyObject* value) {
    if (!value)
        python_failure();
    return py::reinterpret_steal<py::object>(value);
}
Text utf8(PyObject* s, std::size_t limit) {
    require(PyUnicode_CheckExact(s));
    admit(static_cast<std::size_t>(PyUnicode_GET_LENGTH(s)) <= limit);
    Py_ssize_t length = 0;
    const auto* data = PyUnicode_AsUTF8AndSize(s, &length);
    if (!data)
        python_failure();
    admit(static_cast<std::size_t>(length) <= limit);
    return {data, static_cast<std::size_t>(length)};
}
long size_of(PyObject* x, const char* method) {
    auto n = own(PyObject_CallMethod(x, method, nullptr));
    const auto v = PyLong_AsLong(n.ptr());
    if (v == -1 && PyErr_Occurred())
        python_failure();
    return v;
}
std::string integer(PyObject* x, Code too_long = Code::ResourceExceeded) {
    // Hexadecimal conversion avoids CPython's decimal-string digit setting.
    // 2^3402 exceeds 10^1024. Check the actual signed spelling afterwards.
    if (size_of(x, "bit_length") > 3402)
        throw too_long;
    auto h = own(PyNumber_ToBase(x, 16));
    const Integer z(utf8(h.ptr(), number_limit).data());
    return z.str();
}
std::string binary(double x) {
    const auto bits = std::bit_cast<std::uint64_t>(x);
    const int exponent = static_cast<int>((bits >> 52) & 2047U);
    require(exponent != 2047);
    const std::string result = (bits >> 63) ? "-" : "";
    constexpr auto one = std::uint64_t{1} << 52;
    auto m = bits & (one - 1);
    if (exponent != 0)
        m += one;
    if (m == 0)
        return result + "0.0";
    int power = std::max(1, exponent) - 1075;
    if (power < 0) {
        const int k = std::min(std::countr_zero(m), -power);
        m >>= k;
        power += k;
    }
    Integer digits = m;
    if (power >= 0) {
        digits <<= static_cast<unsigned>(power);
        return result + digits.str() + ".0";
    }
    // The odd significand times 5^k has no trailing decimal zero.
    digits *= boost::multiprecision::pow(Integer(5), static_cast<unsigned>(-power));
    return result + digits.str() + "e" + std::to_string(power);
}
std::string decimal(PyObject* x) {
    // Bound the standard CPython _decimal coefficient allocation before
    // asking it for a string. On 32- and 64-bit limbs 1024 digits require
    // fewer than 600 bytes including the object. Check token length exactly.
    admit(size_of(x, "__sizeof__") <= 4096);
    auto finite = own(PyObject_CallMethod(x, "is_finite", nullptr));
    require(finite.ptr() == Py_True);
    auto rendered = own(PyObject_Str(x));
    std::string s(utf8(rendered.ptr(), number_limit));
    std::ranges::replace(s, 'E', 'e');
    if (s.find_first_of(".e") == std::string::npos)
        s += ".0";
    return s;
}
struct Writer {
    PyObject* decimal_type;
    std::string result;
    std::array<PyObject*, 128> stack{};
    std::size_t nodes{}, members{};
    void append(Text text) {
        admit(text.size() <= source_limit - result.size());
        result.append(text);
    }
    void put(char c) {
        admit(result.size() < source_limit);
        result.push_back(c);
    }
    void number(Text token) {
        admit(token.size() <= number_limit);
        append(token);
    }
    void quote(PyObject* x) {
        const auto text = utf8(x, string_limit);
        constexpr Text hex = "0123456789abcdef";
        put('"');
        for (const char c : text) {
            switch (c) {
            case '"':
            case '\\':
                put('\\');
                put(c);
                break;
            case '\b':
                append("\\b");
                break;
            case '\f':
                append("\\f");
                break;
            case '\n':
                append("\\n");
                break;
            case '\r':
                append("\\r");
                break;
            case '\t':
                append("\\t");
                break;
            default: {
                const auto v = static_cast<unsigned char>(c);
                if (v < 32) {
                    append("\\u00");
                    put(hex[v >> 4]);
                    put(hex[v & 15U]);
                } else
                    put(c);
            }
            }
        }
        put('"');
    }
    void container(PyObject* x, std::size_t depth) {
        for (std::size_t i = 0; i < depth; ++i)
            require(stack[i] != x);
        admit(depth < stack.size());
        stack[depth] = x;
        if (PyList_CheckExact(x)) {
            const auto n = PyList_GET_SIZE(x);
            admit(static_cast<std::size_t>(n) <= node_limit - nodes);
            put('[');
            for (Py_ssize_t i = 0; i < n; ++i) {
                if (i)
                    put(',');
                value(PyList_GET_ITEM(x, i), depth + 1);
            }
            put(']');
            return;
        }
        const auto n = static_cast<std::size_t>(PyDict_Size(x));
        admit(n <= node_limit - members && n <= node_limit - nodes);
        members += n;
        put('{');
        Py_ssize_t pos = 0;
        PyObject* key = nullptr;
        PyObject* item = nullptr;
        std::size_t count = 0;
        // Exact dictionaries have unique exact Unicode keys. UTF-8 encoding
        // and JSON quoting are injective; do not coerce other keys to strings.
        while (PyDict_Next(x, &pos, &key, &item)) {
            if (count++)
                put(',');
            quote(key);
            put(':');
            value(item, depth + 1);
        }
        require(count == n);
        put('}');
    }
    void value(PyObject* x, std::size_t depth) {
        admit(nodes < node_limit);
        ++nodes;
        if (PyDict_CheckExact(x) || PyList_CheckExact(x))
            container(x, depth);
        else if (PyUnicode_CheckExact(x))
            quote(x);
        else if (x == Py_None)
            append("null");
        else if (PyBool_Check(x))
            append(x == Py_True ? "true" : "false");
        else if (PyLong_CheckExact(x))
            number(integer(x));
        else if (PyFloat_CheckExact(x))
            number(binary(PyFloat_AS_DOUBLE(x)));
        else if (Py_IS_TYPE(x, reinterpret_cast<PyTypeObject*>(decimal_type)))
            number(decimal(x));
        else
            throw Code::InvalidInput;
    }
};
} // namespace
numeric::Result<std::string> snapshot_dictionary(py::handle document) noexcept try {
    require(document.ptr() && PyDict_CheckExact(document.ptr()));
    auto module = own(PyImport_ImportModule("_decimal"));
    auto type = own(PyObject_GetAttrString(module.ptr(), "Decimal"));
    require(PyType_Check(type.ptr()));
    const auto* t = reinterpret_cast<PyTypeObject*>(type.ptr());
    require((t->tp_flags & Py_TPFLAGS_IMMUTABLETYPE) != 0 && Text(t->tp_name) == "decimal.Decimal");
    Writer writer{type.ptr(), {}};
    writer.value(document.ptr(), 0);
    return std::move(writer.result);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "python.snapshot"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "python.snapshot"));
} catch (...) {
    if (PyErr_Occurred())
        PyErr_Clear();
    return std::unexpected(numeric::Failure(Code::InvalidInput, "python.snapshot"));
}

// Preserve the public decimal spelling for float arguments. Integer text
// must not depend on the interpreter's process-wide decimal digit limit.
numeric::Result<std::string> snapshot_wake_step(py::handle age) noexcept try {
    auto* value = age.ptr();
    require(value);
    if (PyLong_CheckExact(value)) {
        auto seconds = integer(value, Code::InvalidInput);
        require(seconds.size() <= number_limit);
        return seconds;
    }
    require(PyFloat_CheckExact(value) || PyUnicode_CheckExact(value));
    auto text = own(PyObject_Str(value));
    require(PyUnicode_IS_ASCII(text.ptr()) &&
            static_cast<std::size_t>(PyUnicode_GET_LENGTH(text.ptr())) <= number_limit);
    const auto seconds = utf8(text.ptr(), number_limit);
    require(seconds.find('\0') == Text::npos);
    return std::string(seconds);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "run.wake_age_step_seconds"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "run.wake_age_step_seconds"));
} catch (...) {
    if (PyErr_Occurred())
        PyErr_Clear();
    return std::unexpected(numeric::Failure(Code::InvalidInput, "run.wake_age_step_seconds"));
}
} // namespace uvlas::app
