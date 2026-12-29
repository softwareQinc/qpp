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
 * @file qpp/entanglement.hpp
 * @brief Entanglement functions
 */

#ifndef QPP_ENTANGLEMENT_HPP_
#define QPP_ENTANGLEMENT_HPP_

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <limits>
#include <tuple>
#include <type_traits>
#include <vector>

#include <Eigen/Dense>

#include "qpp/entropies.hpp"
#include "qpp/functions.hpp"
#include "qpp/operations.hpp"
#include "qpp/types.hpp"

#include "qpp/classes/exception.hpp"
#include "qpp/classes/gates.hpp"

#include "qpp/internal/util.hpp"

namespace qpp {
/**
 * @brief Schmidt coefficients of the bi-partite pure state \a A
 *
 * @note The sum of the squares of the Schmidt coefficients equals 1
 * @see qpp::schmidtprobs()
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Schmidt coefficients of \a A, ordered in decreasing order, as a real
 * dynamic column vector
 */
template <typename Derived>
dyn_col_vect<realT> schmidtcoeffs(const Eigen::MatrixBase<Derived>& A,
                                  const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::schmidtcoeffs()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_cvect(dims, rA)) {
        throw exception::DimsMismatchCvector(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    return svals(transpose(reshape(rA, dims[1], dims[0])));
}

/**
 * @brief Schmidt coefficients of the bi-partite pure state \a A
 *
 * @note The sum of the squares of the Schmidt coefficients equals 1
 * @see qpp::schmidtprobs()
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Schmidt coefficients of \a A, ordered in decreasing order, as a real
 * dynamic column vector
 */
template <typename Derived>
dyn_col_vect<realT> schmidtcoeffs(const Eigen::MatrixBase<Derived>& A,
                                  idx d = 2) {
    static constexpr char func_name[] = "qpp::schmidtcoeffs()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return schmidtcoeffs(A, dims);
}

/**
 * @brief Schmidt basis on Alice side
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Unitary matrix \f$U\f$ whose columns represent the Schmidt basis
 * vectors on Alice side.
 */
template <typename Derived>
cmat schmidtA(const Eigen::MatrixBase<Derived>& A,
              const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::schmidtA()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_cvect(dims, rA)) {
        throw exception::DimsMismatchCvector(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    return svdU(transpose(reshape(rA, dims[1], dims[0])));
}

/**
 * @brief Schmidt basis on Alice side
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Unitary matrix \f$U\f$ whose columns represent the Schmidt basis
 * vectors on Alice side.
 */
template <typename Derived>
cmat schmidtA(const Eigen::MatrixBase<Derived>& A, idx d = 2) {
    static constexpr char func_name[] = "qpp::schmidtA()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return schmidtA(A, dims);
}

/**
 * @brief Schmidt basis on Bob side
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Unitary matrix \f$V\f$ whose columns represent the Schmidt basis
 * vectors on Bob side.
 */
template <typename Derived>
cmat schmidtB(const Eigen::MatrixBase<Derived>& A,
              const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::schmidtB()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_cvect(dims, rA)) {
        throw exception::DimsMismatchCvector(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    // by default returns U_B^*, we need U_B, i.e., the complex conjugate,
    // i.e., adjoint(transpose(U_B))
    return svdV(transpose(reshape(conjugate(rA), dims[1], dims[0])));
}

/**
 * @brief Schmidt basis on Bob side
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Unitary matrix \f$V\f$ whose columns represent the Schmidt basis
 * vectors on Bob side.
 */
template <typename Derived>
cmat schmidtB(const Eigen::MatrixBase<Derived>& A, idx d = 2) {
    static constexpr char func_name[] = "qpp::schmidtB()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return schmidtB(A, dims);
}

/**
 * @brief Schmidt probabilities of the bi-partite pure state \a A
 *
 * Defined as the squares of the Schmidt coefficients. The sum of the Schmidt
 * probabilities equals 1.
 * @see qpp::schmidtcoeffs()
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Real vector consisting of the Schmidt probabilites of \a A, ordered
 * in decreasing order
 */
template <typename Derived>
std::vector<realT> schmidtprobs(const Eigen::MatrixBase<Derived>& A,
                                const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::schmidtprobs()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_cvect(dims, rA)) {
        throw exception::DimsMismatchCvector(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    std::vector<realT> result;
    dyn_col_vect<realT> scf = schmidtcoeffs(rA, dims);
    for (idx i = 0; i < static_cast<idx>(scf.rows()); ++i) {
        result.emplace_back(std::pow(scf(i), 2));
    }

    return result;
}

/**
 * @brief Schmidt probabilities of the bi-partite pure state \a A
 *
 * Defined as the squares of the Schmidt coefficients. The sum of the Schmidt
 * probabilities equals 1.
 * @see qpp::schmidtcoeffs()
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Real vector consisting of the Schmidt probabilites of \a A, ordered
 * in decreasing order
 */
template <typename Derived>
std::vector<realT> schmidtprobs(const Eigen::MatrixBase<Derived>& A,
                                idx d = 2) {
    static constexpr char func_name[] = "qpp::schmidtprobs()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return schmidtprobs(A, dims);
}

/**
 * @brief Schmidt basis on Alice's and Bob's sides, coefficients and
 * probabilities of the bi-partite pure state \a A
 *
 * @see qpp::schmidtA()
 * @see qpp::schmidtB()
 * @see qpp::schmidtcoeffs()
 * @see qpp::schmidtprobs()
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Tuple of: 1. Unitary matrix \f$U\f$ whose columns represent the
 * Schmidt basis vectors on Alice side, 2. Unitary matrix \f$V\f$ whose columns
 * represent the Schmidt basis vectors on Bob side, 3. Schmidt coefficients of
 * \a A, ordered in decreasing order, as a real dynamic column vector, and 4.
 * Schmidt probabilites of \a A, ordered in decreasing order, as a real dynamic
 * column vector
 */
template <typename Derived>
std::tuple<cmat, cmat, dyn_col_vect<realT>, dyn_col_vect<realT>>
schmidt(const Eigen::MatrixBase<Derived>& A, const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::schmidt()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_cvect(dims, rA)) {
        throw exception::DimsMismatchCvector(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    auto const sv = svd(transpose(reshape(rA, dims[1], dims[0])));

    return std::make_tuple(std::get<0>(sv), conjugate(std::get<2>(sv)),
                           std::get<1>(sv), std::get<1>(sv).cwiseAbs2().eval());
}

/**
 * @brief Schmidt basis on Alice's and Bob's sides, coefficients and
 * probabilities of the bi-partite pure state \a A
 *
 * @see qpp::schmidtA()
 * @see qpp::schmidtB()
 * @see qpp::schmidtcoeffs()
 * @see qpp::schmidtprobs()
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Tuple of: 1. Unitary matrix \f$U\f$ whose columns represent the
 * Schmidt basis vectors on Alice side, 2. Unitary matrix \f$V\f$ whose columns
 * represent the Schmidt basis vectors on Bob side, 3. Schmidt coefficients of
 * \a A, ordered in decreasing order, as a real dynamic column vector, and 4.
 * Schmidt probabilites of \a A, ordered in decreasing order, as a real dynamic
 * column vector
 */
template <typename Derived>
std::tuple<cmat, cmat, dyn_col_vect<realT>, dyn_col_vect<realT>>
schmidt(const Eigen::MatrixBase<Derived>& A, idx d = 2) {
    static constexpr char func_name[] = "qpp::schmidt()";

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(A.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return schmidt(A, dims);
}

/**
 * @brief Entanglement of the bi-partite pure state \a A
 *
 * Defined as the von-Neumann entropy of the reduced density matrix of one of
 * the subsystems
 * @see qpp::entropy()
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Entanglement, with the logarithm in base 2
 */
template <typename Derived>
realT entanglement(const Eigen::MatrixBase<Derived>& A,
                   const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::entanglement()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_cvect(dims, rA)) {
        throw exception::DimsMismatchCvector(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    return entropy(schmidtprobs(rA, dims));
}

/**
 * @brief Entanglement of the bi-partite pure state \a A
 *
 * Defined as the von-Neumann entropy of the reduced density matrix of one of
 * the subsystems
 * @see qpp::entropy()
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Entanglement, with the logarithm in base 2
 */
template <typename Derived>
realT entanglement(const Eigen::MatrixBase<Derived>& A, idx d = 2) {
    static constexpr char func_name[] = "qpp::entanglement()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return entanglement(A, dims);
}

/**
 * @brief G-concurrence of the bi-partite pure state \a A
 *
 * @note Both local dimensions must be equal
 *
 * Uses qpp::logdet() to avoid overflows
 * @see qpp::logdet()
 *
 * @param A Eigen expression
 * @return G-concurrence
 */
// the G-concurrence
template <typename Derived>
realT gconcurrence(const Eigen::MatrixBase<Derived>& A) {
    static constexpr char func_name[] = "qpp::gconcurrence()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check column vector
    if (!internal::check_cvector(rA)) {
        throw exception::MatrixNotCvector(func_name, "A");
    }

    idx d = internal::get_dim_subsys(static_cast<idx>(rA.rows()), 2);

    // check equal local dimensions
    if (d * d != static_cast<idx>(rA.rows())) {
        throw exception::DimsNotEqual(func_name, "A");
    }
    // END EXCEPTION CHECKS

    // we compute exp(logdet()) to avoid underflow
    return d * std::abs(std::exp(realT{2.0} / static_cast<realT>(d) *
                                 logdet(reshape(rA, d, d))));
}

/**
 * @brief Negativity of the bi-partite mixed state \a A
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Negativity
 */
template <typename Derived>
realT negativity(const Eigen::MatrixBase<Derived>& A,
                 const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::negativity()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check square matrix vector
    if (!internal::check_square_mat(rA)) {
        throw exception::MatrixNotSquare(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_mat(dims, rA)) {
        throw exception::DimsMismatchMatrix(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    return (schatten(ptranspose(rA, {0}, dims), 1) - 1.) / 2.;
}

/**
 * @brief Negativity of the bi-partite mixed state \a A
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Negativity
 */
template <typename Derived>
realT negativity(const Eigen::MatrixBase<Derived>& A, idx d = 2) {
    static constexpr char func_name[] = "qpp::negativity()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return negativity(A, dims);
}

/**
 * @brief Logarithmic negativity of the bi-partite mixed state \a A
 *
 * @param A Eigen expression
 * @param dims Dimensions of the bi-partite system
 * @return Logarithmic negativity, with the logarithm in base 2
 */
template <typename Derived>
realT lognegativity(const Eigen::MatrixBase<Derived>& A,
                    const std::vector<idx>& dims) {
    static constexpr char func_name[] = "qpp::lognegativity()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check bi-partite
    if (dims.size() != 2) {
        throw exception::NotBipartite(func_name, "dims");
    }
    // check square matrix vector
    if (!internal::check_square_mat(rA)) {
        throw exception::MatrixNotSquare(func_name, "A");
    }
    // check matching dimensions
    if (!internal::check_dims_match_mat(dims, rA)) {
        throw exception::DimsMismatchMatrix(func_name, "A/dims");
    }
    // END EXCEPTION CHECKS

    return std::log2(2 * negativity(rA, dims) + 1);
}

/**
 * @brief Logarithmic negativity of the bi-partite mixed state \a A
 *
 * @param A Eigen expression
 * @param d Subsystem dimensions
 * @return Logarithmic negativity, with the logarithm in base 2
 */
template <typename Derived>
realT lognegativity(const Eigen::MatrixBase<Derived>& A, idx d = 2) {
    static constexpr char func_name[] = "qpp::lognegativity()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero size
    if (!internal::check_nonzero_size(A)) {
        throw exception::ZeroSize(func_name, "A");
    }

    // check valid dims
    if (d < 2) {
        throw exception::DimsInvalid(func_name, "d");
    }
    // END EXCEPTION CHECKS

    idx n = internal::get_num_subsys(static_cast<idx>(rA.rows()), d);
    std::vector<idx> dims(n, d); // local dimensions vector

    return lognegativity(A, dims);
}

/**
 * @brief Wootters concurrence of the bi-partite qubit mixed state \a A
 *
 * @param A Eigen expression
 * @return Wootters concurrence
 */
template <typename Derived>
realT concurrence(const Eigen::MatrixBase<Derived>& A) {
    static constexpr char func_name[] = "qpp::concurrence()";

    const dyn_mat<typename Derived::Scalar>& rA = A.derived();

    // EXCEPTION CHECKS
    // check zero-size
    if (!internal::check_nonzero_size(rA)) {
        throw exception::ZeroSize(func_name, "A");
    }
    // check square matrix
    if (!internal::check_square_mat(rA)) {
        throw exception::MatrixNotSquare(func_name, "A");
    }
    // check that the state is a 2-qubit state
    if (rA.rows() != 4) {
        throw exception::NotQubitSubsys(func_name, "A");
    }
    // END EXCEPTION CHECKS

    // use at least double precision internally for numerical stability
    using work_realT = std::conditional_t<(std::numeric_limits<realT>::digits <
                                           std::numeric_limits<double>::digits),
                                          double, realT>;
    using work_cplx = std::complex<work_realT>;
    using work_mat = Eigen::Matrix<work_cplx, 4, 4>;

    const work_mat rho = rA.template cast<work_cplx>();

    const work_mat YY = kron(Gates::get_no_thread_local_instance().Y,
                             Gates::get_no_thread_local_instance().Y)
                            .template cast<work_cplx>();

    // factorize rho = V * V.adjoint()
    Eigen::SelfAdjointEigenSolver<work_mat> es(rho);

    const work_mat V =
        es.eigenvectors() *
        es.eigenvalues().cwiseMax(work_realT{0}).cwiseSqrt().asDiagonal();

    // compute the singular values of the spin-flipped overlap matrix
    const work_mat R = V.adjoint() * YY * V.conjugate();
    Eigen::JacobiSVD<work_mat> svd(R);

    // singular values are already sorted in decreasing order
    const auto& s = svd.singularValues();

    return static_cast<realT>(
        std::max(work_realT{0}, s[0] - s[1] - s[2] - s[3]));
}

} /* namespace qpp */

#endif /* QPP_ENTANGLEMENT_HPP_ */
