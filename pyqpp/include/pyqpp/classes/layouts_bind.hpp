/*
 * This file is part of pyqpp.
 *
 * Copyright (c) 2017 - 2026 softwareQ Inc. All rights reserved.
 *
 * MIT License
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

/**
 * @file <pyqpp/classes/layouts_bind.hpp>
 * @brief Bindings for <qpp/classes/layouts.hpp>
 */

#ifndef PYQPP_CLASSES_LAYOUTS_BIND_HPP_
#define PYQPP_CLASSES_LAYOUTS_BIND_HPP_

#include "pyqpp/pyqpp_common.hpp"

inline void init_classes_layouts(py::module_& m) {
    using namespace qpp;

    // ILayout
    py::class_<ILayout>(m, "ILayout",
                        "Abstract interface for qudit placement layouts")
        .def("__call__", &ILayout::operator(), py::arg("xs"),
             "Returns the index corresponding to the given coordinates")
        .def("to_coordinates", &ILayout::to_coordinates, py::arg("i"),
             "Returns the coordinates corresponding to the given index")
        .def("get_dims", &ILayout::get_dims, "Returns the layout dimensions");

    // Lattice
    py::class_<Lattice, ILayout>(
        m, "Lattice", "N-dimensional orthogonal lattice coordinate system")
        .def(py::init<const std::vector<idx>&>(), py::arg("dims"),
             "Constructs a lattice with the given dimensions")
        .def(py::init([](py::args ds) {
                 std::vector<idx> dims;
                 dims.reserve(ds.size());

                 for (const auto& d : ds) {
                     dims.push_back(d.cast<idx>());
                 }

                 return Lattice{dims};
             }),
             "Constructs a lattice from individual dimensions")
        .def(
            "__call__",
            [](const Lattice& self, const std::vector<idx>& xs) {
                return self(xs);
            },
            py::arg("xs"),
            "Returns the index corresponding to the given coordinates")
        .def(
            "__call__",
            [](const Lattice& self, py::args args) {
                std::vector<idx> xs;
                xs.reserve(args.size());

                for (const auto& x : args) {
                    xs.push_back(x.cast<idx>());
                }

                return self(xs);
            },
            "Returns the index corresponding to individual coordinates");

    // PeriodicBoundaryLattice
    py::class_<PeriodicBoundaryLattice, Lattice>(
        m, "PeriodicBoundaryLattice",
        "N-dimensional orthogonal lattice with periodic boundary conditions")
        .def(py::init<const std::vector<idx>&>(), py::arg("dims"),
             "Constructs a periodic lattice with the given dimensions")
        .def(py::init([](py::args ds) {
                 std::vector<idx> dims;
                 dims.reserve(ds.size());

                 for (const auto& d : ds) {
                     dims.push_back(d.cast<idx>());
                 }

                 return PeriodicBoundaryLattice{dims};
             }),
             "Constructs a periodic lattice from individual dimensions");
}

#endif /* PYQPP_CLASSES_LAYOUTS_BIND_HPP_ */
