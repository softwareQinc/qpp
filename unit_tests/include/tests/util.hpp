#ifndef QPP_TESTS_UTIL_HPP_
#define QPP_TESTS_UTIL_HPP_

#include <type_traits>

#include "qpp/types.hpp"

namespace qpp::tests {

/**
 * @brief Tight numerical tolerance
 */
inline constexpr realT tol_tight =
    std::is_same_v<realT, float> ? realT{1e-5} : realT{1e-12};

/**
 * @brief Default numerical tolerance
 */
inline constexpr realT tol = realT{1e-5};

/**
 * @brief Loose numerical tolerance for numerically sensitive operations
 */
inline constexpr realT tol_loose = realT{1e-3};

} /* namespace qpp::tests */

#endif /* QPP_TESTS_UTIL_HPP_ */
