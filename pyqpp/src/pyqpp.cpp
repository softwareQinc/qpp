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

#include "pyqpp/pyqpp_common.hpp"

#include "pyqpp/constants_bind.hpp"
#include "pyqpp/entanglement_bind.hpp"
#include "pyqpp/entropies_bind.hpp"
#include "pyqpp/functions_bind.hpp"
#include "pyqpp/input_output_bind.hpp"
#include "pyqpp/instruments_bind.hpp"
#include "pyqpp/number_theory_bind.hpp"
#include "pyqpp/operations_bind.hpp"
#include "pyqpp/random_bind.hpp"
#include "pyqpp/statistics_bind.hpp"
#include "pyqpp/types_bind.hpp"

#include "pyqpp/classes/codes_bind.hpp"
#include "pyqpp/classes/gates_bind.hpp"
#include "pyqpp/classes/layouts_bind.hpp"
#include "pyqpp/classes/qcircuit_bind.hpp"
#include "pyqpp/classes/qdummy_engine_bind.hpp"
#include "pyqpp/classes/qengine_bind.hpp"
#include "pyqpp/classes/qnoisy_engine_bind.hpp"
#include "pyqpp/classes/random_devices_bind.hpp"
#include "pyqpp/classes/reversible_bind.hpp"
#include "pyqpp/classes/states_bind.hpp"

#include "pyqpp/qasm/qasm_bind.hpp"

#include "pyqpp/pyqpp_specific_bind.hpp"

// The extension module is named `_pyqpp` instead of `pyqpp` to avoid a name
// collision with the Python package `pyqpp`. The package's `__init__.py`
// imports and re-exports symbols from this private extension module.
PYBIND11_MODULE(_pyqpp, m) {
    m.doc() =
        "Python 3 bindings for Quantum++ (https://github.com/softwareQinc/qpp)";

    // OpenMP support
#if defined(QPP_ENABLE_OPENMP) && defined(_OPENMP)
    m.attr("openmp_enabled") = true;
#else
    m.attr("openmp_enabled") = false;
#endif

    init_types(m);

    init_constants(m);
    init_entanglement(m);
    init_entropies(m);
    init_functions(m);
    init_input_output(m);
    init_instruments(m);
    init_number_theory(m);
    init_operations(m);
    init_random(m);
    init_statistics(m);

    init_classes_codes(m);
    init_classes_gates(m);
    init_classes_random_devices(m);
    init_classes_reversible(m);
    init_classes_states(m);
    init_classes_layouts(m);

    init_classes_qcircuit(m);
    init_classes_qengine(m);
    init_classes_qdummy_engine(m);
    init_classes_qnoisy_engine(m);

    init_qasm_qasm(m);

    init_pyqpp_specific(m);
}
