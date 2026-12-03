#include <cmath>

#include "gtest/gtest.h"

#include "tests/util.hpp"

#include "qpp/qpp.hpp"

using namespace qpp;

// Unit testing "qpp/classes/states.hpp"

TEST(qpp_States_j, AllTests) {
    // qubits
    EXPECT_NEAR(0, norm(st.z0 - st.j(0)), tests::tol);
    EXPECT_NEAR(0, norm(st.z1 - st.j(1)), tests::tol);

    // qudits
    for (idx d : std::vector<idx>{1, 3, 5, 10}) {
        for (idx j = 0; j < d; ++j) {
            EXPECT_NEAR(0, norm(mket({j}, d) - st.j(j, d)), tests::tol);
        }
    }

    // exceptions
    EXPECT_THROW(st.j(2), exception::SubsysMismatchDims);
    EXPECT_THROW(st.j(3, 3), exception::SubsysMismatchDims);
    EXPECT_THROW(st.j(0, 0), exception::SubsysMismatchDims);
}

TEST(qpp_States_jn, AllTests) {
    // qubits
    idx n = 1;
    EXPECT_NEAR(0, norm(st.z0 - st.jn(0, n)), tests::tol);
    EXPECT_NEAR(0, norm(st.z1 - st.jn(1, n)), tests::tol);

    n = 2;
    EXPECT_NEAR(0, norm(kron(st.z0, st.z0) - st.jn(0, n)), tests::tol);
    EXPECT_NEAR(0, norm(kron(st.z1, st.z1) - st.jn(1, n)), tests::tol);

    n = 4;
    EXPECT_NEAR(0, norm(kronpow(st.z0, n) - st.jn(0, n)), tests::tol);
    EXPECT_NEAR(0, norm(kronpow(st.z1, n) - st.jn(1, n)), tests::tol);

    // qudits
    idx d = 5;

    n = 1;
    EXPECT_NEAR(0, norm(mket({0}, d) - st.jn(0, n, d)), tests::tol);
    EXPECT_NEAR(0, norm(mket({1}, d) - st.jn(1, n, d)), tests::tol);
    EXPECT_NEAR(0, norm(mket({3}, d) - st.jn(3, n, d)), tests::tol);

    n = 4;
    EXPECT_NEAR(0, norm(kronpow(mket({0}, d), n) - st.jn(0, n, d)), tests::tol);
    EXPECT_NEAR(0, norm(kronpow(mket({1}, d), n) - st.jn(1, n, d)), tests::tol);
    EXPECT_NEAR(0, norm(kronpow(mket({4}, d), n) - st.jn(4, n, d)), tests::tol);
}

TEST(qpp_States_mes, AllTests) {
    // d = 1 (number)
    ket ket_one(1);
    ket_one << 1;
    EXPECT_NEAR(0, norm(st.mes(1) - ket_one), tests::tol);

    // qubits
    EXPECT_NEAR(0, norm(st.mes() - st.b00), tests::tol);

    // qutrits
    idx d = 3;
    ket psi = mket({0, 0}, {d, d}) / std::sqrt(d);
    for (idx i = 1; i < d; ++i) {
        psi += mket({i, i}, {d, d});
    }
    ket mes_qutrit(d * d);
    mes_qutrit << 1, 0, 0, 0, 1, 0, 0, 0, 1;
    mes_qutrit /= std::sqrt(d);
    EXPECT_NEAR(0, norm(st.mes(d) - mes_qutrit), tests::tol);

    // ququads
    d = 4;
    ket mes_ququad(d * d);
    mes_ququad << 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1;
    mes_ququad /= std::sqrt(d);
    EXPECT_NEAR(0, norm(st.mes(d) - mes_ququad), tests::tol);
}

TEST(qpp_States_minus, AllTests) {
    idx n = 1;
    EXPECT_NEAR(0, norm(st.x1 - st.minus(n)), tests::tol);

    n = 2;
    EXPECT_NEAR(0, norm(kron(gt.H, gt.H) * mket({1, 1}) - st.minus(n)),
                tests::tol);

    n = 4;
    EXPECT_NEAR(
        0, norm(kronpow(gt.H, n) * mket(std::vector<idx>(n, 1)) - st.minus(n)),
        tests::tol);
}

TEST(qpp_States_one, AllTests) {
    // qubits

    idx n = 1;
    EXPECT_NEAR(0, norm(st.z1 - st.one(n)), tests::tol);

    n = 2;
    EXPECT_NEAR(0, norm(kron(st.z1, st.z1) - st.one(n)), tests::tol);

    n = 4;
    EXPECT_NEAR(0, norm(kronpow(st.z1, n) - st.one(n)), tests::tol);

    // qudits
    idx d = 5;

    n = 1;
    EXPECT_NEAR(0, norm(mket({1}, d) - st.one(n, d)), tests::tol);

    n = 4;
    EXPECT_NEAR(0, norm(kronpow(mket({1}, d), n) - st.one(n, d)), tests::tol);
}

TEST(qpp_States_plus, AllTests) {
    idx n = 1;
    EXPECT_NEAR(0, norm(st.x0 - st.plus(n)), tests::tol);

    n = 2;
    EXPECT_NEAR(0, norm(kron(gt.H, gt.H) * mket({0, 0}) - st.plus(n)),
                tests::tol);

    n = 4;
    EXPECT_NEAR(
        0, norm(kronpow(gt.H, n) * mket(std::vector<idx>(n, 0)) - st.plus(n)),
        tests::tol);
}

TEST(qpp_States_zero, AllTests) {
    // qubits

    idx n = 1;
    EXPECT_NEAR(0, norm(st.z0 - st.zero(n)), tests::tol);

    n = 2;
    EXPECT_NEAR(0, norm(kron(st.z0, st.z0) - st.zero(n)), tests::tol);

    n = 4;
    EXPECT_NEAR(0, norm(kronpow(st.z0, n) - st.zero(n)), tests::tol);

    // qudits
    idx d = 5;

    n = 1;
    EXPECT_NEAR(0, norm(mket({0}, d) - st.zero(n, d)), tests::tol);

    n = 4;
    EXPECT_NEAR(0, norm(kronpow(mket({0}, d), n) - st.zero(n, d)), tests::tol);
}
