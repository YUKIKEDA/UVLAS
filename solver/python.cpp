#define PY_SSIZE_T_CLEAN
#include "static.hpp"

// setup-python supplies the release CPython import library in both configurations.
#if defined(_MSC_VER) && defined(_DEBUG)
#pragma push_macro("_DEBUG")
#undef _DEBUG
#include <Python.h>
#pragma pop_macro("_DEBUG")
#else
#include <Python.h>
#endif
#include <bit>
#include <memory>

namespace {
using Object = std::unique_ptr<PyObject, decltype(&Py_DecRef)>;

PyObject* decode(const char* json) {
    const Object module{PyImport_ImportModule("json"), Py_DecRef};
    if (!module)
        return nullptr;
    return PyObject_CallMethod(module.get(), "loads", "s", json);
}

uvlas::Report solve(const std::filesystem::path& path, bool cancel) {
    // Restore the interpreter lock on both normal and exceptional exits.
    const std::unique_ptr<PyThreadState, decltype(&PyEval_RestoreThread)> state{
        PyEval_SaveThread(), PyEval_RestoreThread};
    return uvlas::run(path, cancel);
}

PyObject* run(PyObject*, PyObject* args, PyObject* kwargs) {
    static char path_arg[] = "path", cancel_arg[] = "cancel";
    static char* names[] = {path_arg, cancel_arg, nullptr};
    PyObject* path = nullptr;
    PyObject* cancel = Py_False;
    if (!PyArg_ParseTupleAndKeywords(args, kwargs, "O|O:run", names, &path, &cancel))
        return nullptr;
    if (!PyBool_Check(cancel)) {
        PyErr_SetString(PyExc_TypeError, "cancel must be a bool");
        return nullptr;
    }
    try {
        PyObject* converted = nullptr;
#ifdef _WIN32
        if (!PyUnicode_FSDecoder(path, static_cast<void*>(&converted)))
            return nullptr;
        const Object text{converted, Py_DecRef};
        const std::unique_ptr<wchar_t, decltype(&PyMem_Free)> wide{
            PyUnicode_AsWideCharString(text.get(), nullptr), PyMem_Free};
        if (!wide)
            return nullptr;
        const std::filesystem::path input{wide.get()};
#else
        if (!PyUnicode_FSConverter(path, static_cast<void*>(&converted)))
            return nullptr;
        const Object bytes{converted, Py_DecRef};
        const std::filesystem::path input{PyBytes_AS_STRING(bytes.get())};
#endif
        const auto report = solve(input, cancel == Py_True);
        return decode(report.json.c_str());
    } catch (const std::bad_alloc&) {
        return decode(R"({"status":"internal_error","code":5,"message":"allocation failed"})");
    } catch (...) {
        return decode(R"({"status":"internal_error","code":5,"message":"internal solver error"})");
    }
}

PyMethodDef methods[] = {
    // NOLINTNEXTLINE(bugprone-bitwise-pointer-cast) CPython keyword callback ABI.
    {"run", std::bit_cast<PyCFunction>(&run), METH_VARARGS | METH_KEYWORDS,
     "run(path, cancel=False) -> dict\n\nRun a static wing case and return the CLI report."},
    {nullptr, nullptr, 0, nullptr}};
PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_uvlas", nullptr, -1, methods, nullptr, nullptr, nullptr, nullptr};
} // namespace

// NOLINTNEXTLINE(bugprone-reserved-identifier) CPython requires this symbol for _uvlas.
PyMODINIT_FUNC PyInit__uvlas() {
    return PyModule_Create(&module);
}
