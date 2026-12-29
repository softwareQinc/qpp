/*
 * This file is part of Quantum++.
 *
 * Copyright (c) 2017 - 2027 softwareQ Inc. All rights reserved.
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
 * @file qpp/constants.hpp
 * @brief Constants
 */

#ifndef QPP_CONSTANTS_HPP_
#define QPP_CONSTANTS_HPP_

#include <complex>
#include <limits>
#include <string>

#include "qpp/types.hpp"

#include "qpp/classes/exception.hpp"

namespace qpp {
inline namespace literals {
/**
 * @brief User-defined literal for complex \f$i=\sqrt{-1}\f$ (integer overload)
 *
 * Example: @code cplx z = 4_i; // type of z is std::complex<realT> @endcode
 */
constexpr cplx operator""_i(unsigned long long int x) noexcept {
    return {0., static_cast<cplx::value_type>(x)};
}

/**
 * @brief User-defined literal for complex \f$i=\sqrt{-1}\f$ (real overload)
 *
 * Example: @code cplx z = 4.5_i; // type of z is std::complex<realT> @endcode
 */
constexpr cplx operator""_i(long double x) noexcept {
    return {0., static_cast<cplx::value_type>(x)};
}

/**
 * @brief User-defined literal for complex \f$i=\sqrt{-1}\f$ (integer overload)
 *
 * Example: @code auto z = 4_if; // type of z is std::complex<float> @endcode
 */
constexpr std::complex<float> operator""_if(unsigned long long int x) noexcept {
    return {0., static_cast<float>(x)};
}

/**
 * @brief User-defined literal for complex \f$i=\sqrt{-1}\f$ (real overload)
 *
 * Example: @code auto z = 4.5_if; // type of z is std::complex<float> @endcode
 */
constexpr std::complex<float> operator""_if(long double x) noexcept {
    return {0., static_cast<float>(x)};
}

} /* namespace literals */

/**
 * @brief \f$\pi\f$
 */
constexpr realT pi = 3.141592653589793238462643383279502884;
/**
 * @brief Base of natural logarithm, \f$e\f$
 */
constexpr realT ee = 2.718281828459045235360287471352662497;

/**
 * @brief Used to denote infinity in realT precision
 */
constexpr realT infty = std::numeric_limits<realT>::infinity();

/**
 * @brief D-th root of unity
 *
 * @param D Non-negative integer
 * @return D-th root of unity \f$\exp(2\pi i/D)\f$
 */
inline cplx omega(idx D) {
    static constexpr char func_name[] = "qpp::omega()";

    // EXCEPTION CHECKS
    // check zero size
    if (D == 0) {
        throw exception::OutOfRange(func_name, "D");
    }
    // END EXCEPTION CHECKS

    return std::exp(static_cast<cplx::value_type>(2.0 * pi) * 1_i /
                    static_cast<cplx::value_type>(D));
}

/**
 * @brief Tuple indices for the return value of qpp::measure(),
 * qpp::measure_seq(), etc.
 */
namespace measure_idx {
inline constexpr auto res = 0;
inline constexpr auto prob = 1;
inline constexpr auto st = 2;
} /* namespace measure_idx */

} /* namespace qpp */

#endif /* QPP_CONSTANTS_HPP_ */
