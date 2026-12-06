# pyqpp - Python bindings for Quantum++

---

## Overview

**pyqpp** provides modern Python 3 bindings for the
[**Quantum++**](https://github.com/softwareQinc/qpp) C++ library, offering
access to its comprehensive API, including quantum computing primitives,
circuit construction and manipulation tools, high-performance circuit
simulation engines, and a wide range of utility functions.

The bindings are implemented using
[pybind11](https://github.com/pybind/pybind11), providing a clean, intuitive,
and Pythonic interface while preserving the performance and efficiency of the
underlying C++ implementation.

The bindings are easy to extend; see the
<a href="#custom-bindings">Custom bindings</a> section for guidance.

Illustrative examples are provided in
[`examples`](https://github.com/softwareQinc/qpp/tree/main/pyqpp/examples).

---

## Installation instructions

**pyqpp** is available on [PyPI](https://pypi.org/project/pyqpp).
Prebuilt wheels with OpenMP support are provided for Linux, macOS, and Windows
on both x86-64 and ARM64 architectures.

Install the latest stable release using `pip`

```shell
pip install pyqpp
```

Alternatively, install the development version directly from GitHub

```shell
pip install git+https://github.com/softwareQinc/qpp
```

Installing from source requires the same build dependencies as
**Quantum++**, along with the Python-specific build dependencies.

---

## OpenQASM circuits

Use `pyqpp.qasm.read_from_file()` to obtain the `qpp::QCircuit` representation
of an OpenQASM 2.0 file.

---

## Custom bindings

To wrap a custom function, use `pybind11::module::def`, such as

```cpp
template<typename Func, typename ...Extra>
module &def(const char *name_, Func &&f, const Extra&... extra)
```

Here `Func` can be a plain C++ function, a function pointer, or a lambda
function. For example, consider the `qpp::randU()` function

```cpp
cmat randU(idx D = 2);
```

which is wrapped as

```cpp
PYBIND11_MODULE(pyqpp, m) {
    ...

    m.def("randU", &qpp::randU,
          "Generates a random unitary matrix (Haar measure).",
          py::arg("D") = 2);

    ...
}
```

---

## Template functions

We cannot wrap templated functions; instead, we must explicitly instantiate
them. For example, consider the `qpp::norm()` function

```cpp
template <typename Derived>
double norm(const Eigen::MatrixBase<Derived>& A);
```

One way to wrap this is

```cpp
PYBIND11_MODULE(pyqpp, m) {
    ...

    m.def("norm", [](const cmat& A) { return qpp::norm(A); }, "Frobenius norm");
    m.def("norm", [](const ket& A) { return qpp::norm(A); }, "Frobenius norm");

    ...
}
```

This creates the overloaded `pyqpp.norm()` function, which can accept
`qpp::ket` or `qpp::cmat` types. To avoid repetition of boilerplate code, we
can templatize the binding

```cpp
template<typename T>
void def_norm(pybind11::module &m) {
    m.def("norm", [](const T& A) { return qpp::norm(A); }, "Frobenius norm");
}

PYBIND11_MODULE(pyqpp, m) {
    ...

    def_norm<cmat>(m);
    def_norm<ket>(m);

    ...
}
```
