#include <cmath>
#include <vector>

#include "gtest/gtest.h"

#include "tests/util.hpp"

#include "qpp/qpp.hpp"

using namespace qpp;

// Unit testing "qpp/operations.hpp"

TEST(qpp_apply, Channel) {
    const cmat rho = prj(st.x0);
    EXPECT_LT((qpp::apply(rho, std::vector<cmat>{gt.Id(2)}) - rho).norm(),
              tests::tol_tight);
    EXPECT_LT(
        (qpp::apply(prj(st.z0), std::vector<cmat>{gt.X}) - prj(st.z1)).norm(),
        tests::tol_tight);
}

TEST(qpp_apply, Qubits) {
    // pure states
    // 1 qubit
    ket psi = 1_ket;
    // X, Y, Z and H
    ket resultX = apply(psi, gt.X, {0}, std::vector<idx>({2}));
    EXPECT_EQ(0_ket, resultX);
    ket resultY = apply(psi, gt.Y, {0}, std::vector<idx>({2}));
    EXPECT_EQ(-1_i * 0_ket, resultY);
    ket resultZ = apply(psi, gt.Z, {0}, std::vector<idx>({2}));
    EXPECT_EQ(-1_ket, resultZ);
    ket resultH = apply(psi, gt.H, {0}, std::vector<idx>({2}));
    EXPECT_NEAR(0, norm(resultH - (0_ket - 1_ket) / std::sqrt(2)), tests::tol);

    // 2 qubits
    psi = 0.8 * 00_ket + 0.6 * 11_ket;
    resultX = apply(psi, gt.X, {1}, {2, 2});
    EXPECT_EQ(0.8 * 01_ket + 0.6 * 10_ket, resultX);
    resultY = apply(psi, gt.Y, {1}, {2, 2});
    EXPECT_EQ(0.8_i * 01_ket - 0.6_i * 10_ket, resultY);
    resultZ = apply(psi, gt.Z, {1}, {2, 2});
    EXPECT_EQ(0.8 * 00_ket - 0.6 * 11_ket, resultZ);
    ket resultCNOT = apply(psi, gt.CNOT, {0, 1}, {2, 2});
    EXPECT_EQ(0.8 * 00_ket + 0.6 * 10_ket, resultCNOT);
    resultCNOT = apply(psi, gt.CNOT, {1, 0}, {2, 2});
    EXPECT_EQ(0.8 * 00_ket + 0.6 * 01_ket, resultCNOT);
    ket resultZZ = apply(psi, kron(gt.Z, gt.Z), {0, 1}, {2, 2});
    EXPECT_EQ(0.8 * 00_ket + 0.6 * 11_ket, resultZZ);

    // 4 qubits
    psi = 0.8 * 0000_ket + 0.6 * 1111_ket;
    ket resultXZ = apply(psi, kron(gt.X, gt.Z), {1, 2}, {2, 2, 2, 2});
    EXPECT_EQ(0.8 * 0100_ket - 0.6 * 1011_ket, resultXZ);
    resultXZ = apply(psi, kron(gt.X, gt.Z), {2, 1}, {2, 2, 2, 2});
    EXPECT_EQ(0.8 * 0010_ket - 0.6 * 1101_ket, resultXZ);
    ket resultTOF = apply(psi, gt.TOF, {1, 2, 0}, {2, 2, 2, 2});
    EXPECT_EQ(0.8 * 0000_ket + 0.6 * 0111_ket, resultTOF);
}

TEST(qpp_apply, Qudits) {
    // pure states
    idx d = 3;
    // 1 qudit

    // 2 qudits
    ket psi = mket({0, 0}, d) + mket({1, 0}, d) / std::sqrt(2);
    ket result = apply(psi, gt.Xd(d), {0}, d);
    ket expected = mket({1, 0}, d) + mket({2, 0}, d) / std::sqrt(2);
    EXPECT_NEAR(0, norm(result - expected), tests::tol);

    // 4 qudits

    // mixed states
    // 2 qudits
    cmat rho = 0.6 * prj(mket({0, 0}, d) + mket({1, 0}, d) / std::sqrt(2)) +
               0.4 * prj(mket({0, 1}, d) + mket({1, 1}, d) / std::sqrt(2));
    cmat result_rho = apply(rho, gt.Xd(d), {0}, d);
    cmat expected_rho =
        0.6 * prj(mket({1, 0}, d) + mket({2, 0}, d) / std::sqrt(2)) +
        0.4 * prj(mket({1, 1}, d) + mket({2, 1}, d) / std::sqrt(2));
    EXPECT_NEAR(0, norm(result_rho - expected_rho), tests::tol);
}

TEST(qpp_apply, SubsysChannel) {
    const cmat rho = mprj({2, 1}, std::vector<idx>{3, 2});
    EXPECT_LT((apply(rho, std::vector<cmat>{gt.Xd(3)}, {0}, {3, 2}) -
               mprj({0, 1}, std::vector<idx>{3, 2}))
                  .norm(),
              tests::tol_tight);
}

TEST(qpp_apply, SubsysChannelQubits) {
    const cmat rho = mprj({1, 0});
    EXPECT_LT((apply(rho, std::vector<cmat>{gt.X}, {1}) - mprj({1, 1})).norm(),
              tests::tol_tight);
}

TEST(qpp_apply_diag, AllTests) {
    const std::vector<idx> dims{3, 2};
    const ket psi = randket(6);
    const cmat rho = randrho(6);
    const ket diag = ket::Random(6);
    const cmat diag_mat = diag.asDiagonal();

    ket psi_expected = psi;
    apply_diag_inplace(psi_expected, diag, {0, 1}, dims);
    EXPECT_LT((apply_diag(psi, diag, {0, 1}, dims) - psi_expected).norm(),
              tests::tol_tight);

    cmat rho_expected = rho;
    apply_diag_inplace(rho_expected, diag, {0, 1}, dims);
    EXPECT_LT((apply_diag(rho, diag, {0, 1}, dims) - rho_expected).norm(),
              tests::tol_tight);

    EXPECT_THROW(apply_diag(psi, diag_mat, {0, 1}, dims),
                 exception::MatrixNotVector);
    EXPECT_THROW(apply_diag(psi, ket::Random(3), {0, 1}, dims),
                 exception::MatrixMismatchSubsys);
}

TEST(qpp_apply_diag, Qubits) {
    ket diag(2);
    diag << 1, 1_i;
    const ket psi = 0.6 * 00_ket + 0.8 * 11_ket;
    const ket expected = 0.6 * 00_ket + 0.8_i * 11_ket;

    EXPECT_LT(norm(apply_diag(psi, diag, {1}) - expected), tests::tol_tight);

    const cmat rho = prj(psi);
    EXPECT_LT(norm(apply_diag(rho, diag, {1}) - prj(expected)),
              tests::tol_tight);
}

TEST(qpp_apply_diag_inplace, Qubits) {
    ket diag(2);
    diag << 1, 1_i;
    const ket psi = 0.6 * 00_ket + 0.8 * 11_ket;
    const ket expected = 0.6 * 00_ket + 0.8_i * 11_ket;

    ket result = psi;
    apply_diag_inplace(result, diag, {1});
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    apply_diag_inplace(rho, diag, {1});
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    EXPECT_THROW(apply_diag_inplace(result, gt.X, {1}),
                 exception::MatrixNotVector);
    EXPECT_THROW(apply_diag_inplace(result, ket::Ones(3), {1}),
                 exception::DimsMismatchVector);
}

TEST(qpp_apply_diag_inplace, Qudits) {
    const std::vector<idx> dims{3, 2};
    ket diag(3);
    diag << 1, 1_i, -1;
    const ket psi = 0.6 * mket({1, 0}, dims) + 0.8 * mket({2, 1}, dims);
    const ket expected = 0.6_i * mket({1, 0}, dims) - 0.8 * mket({2, 1}, dims);

    ket result = psi;
    apply_diag_inplace(result, diag, {0}, dims);
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    apply_diag_inplace(rho, diag, {0}, dims);
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    // Check the out-of-place explicit-dimensions overload independently, too.
    EXPECT_LT(norm(apply_diag(psi, diag, {0}, dims) - expected),
              tests::tol_tight);
    EXPECT_LT(norm(apply_diag(prj(psi), diag, {0}, dims) - prj(expected)),
              tests::tol_tight);
}

TEST(qpp_apply_inplace, Qubits) {
    const ket psi = 0.6 * 00_ket + 0.8_i * 11_ket;
    const ket expected = 0.6 * 01_ket + 0.8_i * 10_ket;

    ket result = psi;
    apply_inplace(result, gt.X, {1});
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    apply_inplace(rho, gt.X, {1});
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    EXPECT_THROW(apply_inplace(result, gt.X, {2}),
                 exception::SubsysMismatchDims);
}

TEST(qpp_apply_inplace, Qudits) {
    const std::vector<idx> dims{3, 2};
    const ket psi = 0.6 * mket({0, 1}, dims) + 0.8_i * mket({2, 0}, dims);
    const ket expected = 0.6 * mket({1, 1}, dims) + 0.8_i * mket({0, 0}, dims);

    ket result = psi;
    apply_inplace(result, gt.Xd(3), {0}, dims);
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    apply_inplace(rho, gt.Xd(3), {0}, dims);
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);
}

TEST(qpp_applyCTRL, Qubits) {
    EXPECT_LT((applyCTRL(mket({1, 0}), gt.X, {0}, {1}) - mket({1, 1})).norm(),
              tests::tol_tight);
    EXPECT_LT((applyCTRL(mket({0, 0}), gt.X, {0}, {1}) - mket({0, 0})).norm(),
              tests::tol_tight);
    EXPECT_LT((applyCTRL(mprj({1, 0}), gt.X, {0}, {1}) - mprj({1, 1})).norm(),
              tests::tol_tight);
}

TEST(qpp_applyCTRL, Qudits) {
    idx d = 3;
    idx n = 4;
    std::vector<idx> dims(n, d); // 4 qutrits
    idx D = prod(dims);          // total dimension

    std::vector<idx> ctrl{0, 2};   // control
    std::vector<idx> target{1, 3}; // target

    idx Dtarget = 1; // dimension of the target subsystems
    for (auto i : target) {
        Dtarget *= dims[i]; // compute it here
    }

    // ket
    ket psi = mket({2, 1, 2, 1}, d);
    psi = applyCTRL(psi, kron(gt.Xd(3), gt.Xd(3)), ctrl, target, dims);
    ket expected = mket({2, 0, 2, 0}, d);
    EXPECT_NEAR(0, norm(psi - expected), tests::tol);

    // ket, with shift
    std::vector<idx> shift{1, 2};
    psi = mket({2, 1, 1, 1}, d); // will behave as if |0101>
    psi = applyCTRL(psi, kron(gt.Xd(3), gt.Xd(3)), ctrl, target, dims, shift);
    expected = mket({2, 1, 1, 1}, d);
    EXPECT_NEAR(0, norm(psi - expected), tests::tol);

    // density matrix
    psi = mket({2, 0, 2, 0}, d);
    cmat rho =
        applyCTRL(prj(psi), kron(gt.Xd(3), gt.Xd(3)), ctrl, target, dims);
    cmat expected_rho = mprj({2, 2, 2, 2}, d);
    EXPECT_NEAR(0, norm(rho - expected_rho), tests::tol);

    // density matrix, with shift
    shift = {1, 2};
    psi = mket({1, 0, 0, 0}, d); // will behave as if |2020>
    rho = applyCTRL(prj(psi), kron(gt.Xd(3), gt.Xd(3)), ctrl, target, dims,
                    shift);
    expected_rho = mprj({1, 2, 0, 2}, d);
    EXPECT_NEAR(0, norm(rho - expected_rho), tests::tol);

    // some random n qudit pure state
    psi = randket(D);

    rho = psi * adjoint(psi); // the corresponding density matrix
    cmat U = randU(Dtarget);  // some random unitary on the target

    // applyCTRL on pure state
    ket A = applyCTRL(psi, U, ctrl, target, dims);

    // applyCTRL on density matrix
    cmat B = applyCTRL(rho, U, ctrl, target, dims);

    // result when using CTRL-U|psi><psi|CTRL-U^\dagger
    cmat result_psi = A * adjoint(A);
    // result when using CTRL-U(rho)CTRL-U^\dagger
    const cmat& result_rho = B;

    realT res = norm(result_psi - result_rho);
    EXPECT_NEAR(0, res, tests::tol);
}

TEST(qpp_applyCTRL_diag, MultipleControls) {
    // Controls must have the same effective value; the gate is raised to
    // that value, not to the base-d integer formed by the control digits.
    for (idx d : {idx{2}, idx{3}}) {
        ket diag = ket::Ones(d);
        diag(1) = 1_i;
        const ket psi = 0.6 * mket({0, 1, 1}, d) + 0.8 * mket({1, 1, 1}, d);
        const ket expected =
            0.6 * mket({0, 1, 1}, d) + 0.8_i * mket({1, 1, 1}, d);

        EXPECT_LT(norm(applyCTRL_diag(psi, diag, {0, 1}, {2}, d) - expected),
                  tests::tol_tight);
        EXPECT_LT(norm(applyCTRL_diag(prj(psi), diag, {0, 1}, {2}, d) -
                       prj(expected)),
                  tests::tol_tight);
    }
}

TEST(qpp_applyCTRL_diag, MultipleTargets) {
    // Cover both specialized two-target and general multi-target kernels.
    for (idx d : {idx{2}, idx{3}}) {
        for (idx n : {idx{3}, idx{4}}) {
            const std::vector<idx> dims(n, d);
            std::vector<idx> target;
            for (idx i = n; i-- > 1;) {
                target.push_back(i); // deliberately reversed target order
            }

            const idx D = prod(dims);
            ket diag = ket::Ones(D / d);
            // Only target subsystem 1 is |1>, hence its reversed index is 1.
            diag(1) = 1_i;

            std::vector<idx> inactive(n, 0);
            inactive[1] = 1;
            std::vector<idx> active = inactive;
            active[0] = 1;
            const ket psi = 0.6 * mket(inactive, d) + 0.8 * mket(active, d);
            const ket expected =
                0.6 * mket(inactive, d) + 0.8_i * mket(active, d);

            EXPECT_LT(
                norm(applyCTRL_diag(psi, diag, {0}, target, dims) - expected),
                tests::tol_tight);
            EXPECT_LT(norm(applyCTRL_diag(prj(psi), diag, {0}, target, dims) -
                           prj(expected)),
                      tests::tol_tight);
        }
    }
}

TEST(qpp_applyCTRL_diag, Qubits) {
    ket diag(2);
    diag << 1, 1_i;
    const ket psi = 0.6 * 01_ket + 0.8 * 11_ket;
    const ket expected = 0.6 * 01_ket + 0.8_i * 11_ket;

    EXPECT_LT(norm(applyCTRL_diag(psi, diag, {0}, {1}) - expected),
              tests::tol_tight);
    EXPECT_LT(norm(applyCTRL_diag(prj(psi), diag, {0}, {1}) - prj(expected)),
              tests::tol_tight);

    EXPECT_THROW(applyCTRL_diag(psi, gt.X, {0}, {1}),
                 exception::MatrixNotVector);
    EXPECT_THROW(applyCTRL_diag(psi, ket::Ones(3), {0}, {1}),
                 exception::MatrixMismatchSubsys);
    EXPECT_THROW(applyCTRL_diag(psi, diag, {0}, {1}, 2, std::vector<idx>{2}),
                 exception::OutOfRange);
}

TEST(qpp_applyCTRL_diag, Qudits) {
    const idx d = 3;
    const std::vector<idx> dims{d, d};
    const std::vector<idx> shift{1};
    ket diag(3);
    diag << 1, 1_i, -1;
    const ket psi = 0.6 * mket({0, 1}, d) + 0.8 * mket({1, 1}, d);
    // The shifted control values are 1 and 2: phases i and -1.
    const ket expected = 0.6_i * mket({0, 1}, d) - 0.8 * mket({1, 1}, d);

    EXPECT_LT(norm(applyCTRL_diag(psi, diag, {0}, {1}, dims, shift) - expected),
              tests::tol_tight);
    EXPECT_LT(norm(applyCTRL_diag(prj(psi), diag, {0}, {1}, dims, shift) -
                   prj(expected)),
              tests::tol_tight);
}

TEST(qpp_applyCTRL_diag_inplace, Qubits) {
    ket diag(2);
    diag << 1, 1_i;
    const ket psi = 0.6 * 01_ket + 0.8 * 11_ket;
    const ket expected = 0.6_i * 01_ket + 0.8 * 11_ket;
    const std::vector<idx> shift{1};

    ket result = psi;
    applyCTRL_diag_inplace(result, diag, {0}, {1}, 2, shift);
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyCTRL_diag_inplace(rho, diag, {0}, {1}, 2, shift);
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    EXPECT_THROW(applyCTRL_diag_inplace(result, diag, {0}, {0}),
                 exception::OutOfRange);
    EXPECT_THROW(applyCTRL_diag_inplace(result, diag, {0}, {1}, 2,
                                        std::vector<idx>{0, 1}),
                 exception::SizeMismatch);
}

TEST(qpp_applyCTRL_diag_inplace, Qudits) {
    const idx d = 3;
    const std::vector<idx> dims{d, d};
    ket diag(3);
    diag << 1, 1_i, -1;
    const ket psi = 0.6 * mket({1, 1}, d) + 0.8 * mket({2, 1}, d);
    const ket expected = 0.6_i * mket({1, 1}, d) - 0.8 * mket({2, 1}, d);

    ket result = psi;
    applyCTRL_diag_inplace(result, diag, {0}, {1}, dims);
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyCTRL_diag_inplace(rho, diag, {0}, {1}, dims);
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);
}

TEST(qpp_applyCTRL_fan, Qubits) {
    const idx n = 6; // total qubits
    const idx D = internal::ipow_rounded<idx>(2, n);
    const std::vector<idx> dims(n, 2);

    // worst-ish case: half controls, half targets (disjoint)
    const idx m = n / 2;
    std::vector<idx> ctrl(m);
    std::vector<idx> target(m);
    for (idx i = 0; i < m; ++i) {
        ctrl[i] = i;       // 0..m-1
        target[i] = m + i; // m..2m-1
    }

    // -------------------------------------------------------------------------
    // A) ket: deterministic, no shift
    // -------------------------------------------------------------------------
    {
        // controls all |1>, targets all |0> -> X flips all targets -> targets
        // |1>
        std::vector<idx> midx(n, 0);
        for (idx i = 0; i < m; ++i) {
            midx[ctrl[i]] = 1;
        }
        ket psi = mket(midx, 2);

        // signature expects shift, so pass the "no shift" vector
        const std::vector<idx> shift(m, 0);
        ket out = applyCTRL_fan(psi, gt.X, ctrl, target, dims, shift);

        std::vector<idx> exp_midx = midx;
        for (idx i = 0; i < m; ++i) {
            exp_midx[target[i]] = 1;
        }
        ket expected = mket(exp_midx, 2);

        EXPECT_NEAR(0.0, norm(out - expected), tests::tol_tight);
    }

    // -------------------------------------------------------------------------
    // B) ket: deterministic, with shift
    // -------------------------------------------------------------------------
    {
        // negate first and last control
        std::vector<idx> shift(m, 0);
        shift[0] = 1;
        shift[m - 1] = 1;

        // ctrl pattern required: (0,1,0) on ctrl[0..2]
        std::vector<idx> midx(n, 0);
        midx[ctrl[0]] = 0;
        midx[ctrl[1]] = 1;
        midx[ctrl[2]] = 0;
        ket psi = mket(midx, 2);

        ket out = applyCTRL_fan(psi, gt.X, ctrl, target, dims, shift);

        std::vector<idx> exp_midx = midx;
        for (idx i = 0; i < m; ++i) {
            exp_midx[target[i]] = 1;
        }
        ket expected = mket(exp_midx, 2);

        EXPECT_NEAR(0.0, norm(out - expected), tests::tol_tight);
    }

    // -------------------------------------------------------------------------
    // C) ket: control pattern doesn't match -> unchanged
    // -------------------------------------------------------------------------
    {
        std::vector<idx> shift(m, 0);
        shift[0] = 1;
        shift[m - 1] = 1;

        // start from the matching pattern, then break ctrl[1]
        std::vector<idx> midx(n, 0);
        midx[ctrl[0]] = 0;
        midx[ctrl[1]] = 1;
        midx[ctrl[2]] = 0;
        midx[ctrl[1]] = 0; // break (non-negated) control condition

        ket psi = mket(midx, 2);
        ket out = applyCTRL_fan(psi, gt.X, ctrl, target, dims, shift);

        EXPECT_NEAR(0.0, norm(out - psi), tests::tol_tight);
    }

    // -------------------------------------------------------------------------
    // D) density matrix: deterministic, no shift
    // -------------------------------------------------------------------------
    {
        std::vector<idx> midx(n, 0);
        for (idx i = 0; i < m; ++i) {
            midx[ctrl[i]] = 1;
        }
        ket psi = mket(midx, 2);

        const std::vector<idx> shift(m, 0);
        cmat rho = applyCTRL_fan(prj(psi), gt.X, ctrl, target, dims, shift);

        std::vector<idx> exp_midx = midx;
        for (idx i = 0; i < m; ++i) {
            exp_midx[target[i]] = 1;
        }
        cmat expected_rho = prj(mket(exp_midx, 2));

        EXPECT_NEAR(0.0, norm(rho - expected_rho), tests::tol_tight);
    }

    // -------------------------------------------------------------------------
    // E) density matrix: deterministic, with shift
    // -------------------------------------------------------------------------
    {
        std::vector<idx> shift(m, 0);
        shift[0] = 1;
        shift[m - 1] = 1;

        std::vector<idx> midx(n, 0);
        midx[ctrl[0]] = 0;
        midx[ctrl[1]] = 1;
        midx[ctrl[2]] = 0;
        ket psi = mket(midx, 2);

        cmat rho = applyCTRL_fan(prj(psi), gt.X, ctrl, target, dims, shift);

        std::vector<idx> exp_midx = midx;
        for (idx i = 0; i < m; ++i) {
            exp_midx[target[i]] = 1;
        }
        cmat expected_rho = prj(mket(exp_midx, 2));

        EXPECT_NEAR(0.0, norm(rho - expected_rho), tests::tol_tight);
    }

    // -------------------------------------------------------------------------
    // F) random consistency: ket vs density (same operation)
    // -------------------------------------------------------------------------
    {
        ket psi = randket(D);
        cmat rho = psi * adjoint(psi);

        const std::vector<idx> shift(m, 0);
        const cmat U = randU(2);

        ket A = applyCTRL_fan(psi, U, ctrl, target, dims, shift);
        cmat B = applyCTRL_fan(rho, U, ctrl, target, dims, shift);

        const cmat result_psi = A * adjoint(A);
        const realT res = norm(result_psi - B);

        EXPECT_NEAR(0.0, norm(result_psi - adjoint(result_psi)),
                    tests::tol_tight);
        EXPECT_NEAR(0.0, norm(B - adjoint(B)), tests::tol_tight);
        EXPECT_NEAR(0.0, res, tests::tol_tight);
    }
}

TEST(qpp_applyCTRL_fan, Qudits) {
    idx d = 3;
    idx n = 4;
    std::vector<idx> dims(n, d); // 4 qutrits
    idx D = prod(dims);          // total dimension

    std::vector<idx> ctrl{0, 2};   // control
    std::vector<idx> target{1, 3}; // target

    // ket
    ket psi = mket({2, 1, 2, 1}, d);
    psi = applyCTRL_fan(psi, gt.Xd(3), ctrl, target, dims);
    ket expected = mket({2, 0, 2, 0}, d);
    EXPECT_NEAR(0, norm(psi - expected), tests::tol);

    // ket, with shift
    std::vector<idx> shift{1, 2};
    psi = mket({2, 1, 1, 1}, d); // will behave as if |0101>
    psi = applyCTRL_fan(psi, gt.Xd(3), ctrl, target, dims, shift);
    expected = mket({2, 1, 1, 1}, d);
    EXPECT_NEAR(0, norm(psi - expected), tests::tol);

    // density matrix
    psi = mket({2, 0, 2, 0}, d);
    cmat rho = applyCTRL_fan(prj(psi), gt.Xd(3), ctrl, target, dims);
    cmat expected_rho = mprj({2, 2, 2, 2}, d);
    EXPECT_NEAR(0, norm(rho - expected_rho), tests::tol);

    // density matrix, with shift
    shift = {1, 2};
    psi = mket({1, 0, 0, 0}, d); // will behave as if |2020>
    rho = applyCTRL_fan(prj(psi), gt.Xd(3), ctrl, target, dims, shift);
    expected_rho = mprj({1, 2, 0, 2}, d);
    EXPECT_NEAR(0, norm(rho - expected_rho), tests::tol);

    // some random n qudit pure state
    psi = randket(D);

    rho = psi * adjoint(psi); // the corresponding density matrix
    cmat U = randU(d);        // some random unitary

    // applyCTRL on pure state
    ket A = applyCTRL_fan(psi, U, ctrl, target, dims);

    // applyCTRL on density matrix
    cmat B = applyCTRL_fan(rho, U, ctrl, target, dims);

    // result when using CTRL-U|psi><psi|CTRL-U^\dagger
    cmat result_psi = A * adjoint(A);
    // result when using CTRL-U(rho)CTRL-U^\dagger
    const cmat& result_rho = B;

    realT res = norm(result_psi - result_rho);
    EXPECT_NEAR(0, res, tests::tol);
}

TEST(qpp_applyCTRL_fan_inplace, Qubits) {
    const ket psi = 0.6 * 000_ket + 0.8_i * 100_ket;
    const ket expected = 0.6 * 000_ket + 0.8_i * 111_ket;

    ket result = psi;
    applyCTRL_fan_inplace(result, gt.X, {0}, {1, 2});
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyCTRL_fan_inplace(rho, gt.X, {0}, {1, 2});
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    EXPECT_THROW(applyCTRL_fan_inplace(result, gt.X, {0}, {0, 1}),
                 exception::OutOfRange);
}

TEST(qpp_applyCTRL_fan_inplace, Qudits) {
    const idx d = 3;
    const std::vector<idx> dims{d, d, d};
    const std::vector<idx> shift{1};
    const ket psi = 0.6 * mket({2, 0, 0}, d) + 0.8_i * mket({1, 0, 1}, d);
    // The shifted control values are 0 and 2: identity and X^2 on both targets.
    const ket expected = 0.6 * mket({2, 0, 0}, d) + 0.8_i * mket({1, 2, 0}, d);

    ket result = psi;
    applyCTRL_fan_inplace(result, gt.Xd(d), {0}, {2, 1}, dims, shift);
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyCTRL_fan_inplace(rho, gt.Xd(d), {0}, {2, 1}, dims, shift);
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);
}

TEST(qpp_applyCTRL_inplace, Qubits) {
    const ket psi = 0.6 * 00_ket + 0.8_i * 10_ket;
    const ket expected = 0.6 * 00_ket + 0.8_i * 11_ket;

    ket result = psi;
    applyCTRL_inplace(result, gt.X, {0}, {1});
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyCTRL_inplace(rho, gt.X, {0}, {1});
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    // Shift the control so that X acts on the |0> control branch.
    result = psi;
    applyCTRL_inplace(result, gt.X, {0}, {1}, 2, std::vector<idx>{1});
    EXPECT_LT(norm(result - (0.6 * 01_ket + 0.8_i * 10_ket)), tests::tol_tight);

    EXPECT_THROW(applyCTRL_inplace(result, gt.X, {0}, {0}),
                 exception::OutOfRange);
}

TEST(qpp_applyCTRL_inplace, Qudits) {
    const idx d = 3;
    const std::vector<idx> dims{d, d};
    const std::vector<idx> shift{1};
    const ket psi = 0.6 * mket({0, 0}, d) + 0.8_i * mket({1, 1}, d);
    // The shifted control values are 1 and 2: apply X and X^2.
    const ket expected = 0.6 * mket({0, 1}, d) + 0.8_i * mket({1, 0}, d);

    ket result = psi;
    applyCTRL_inplace(result, gt.Xd(d), {0}, {1}, dims, shift);
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyCTRL_inplace(rho, gt.Xd(d), {0}, {1}, dims, shift);
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);
}

TEST(qpp_applyQFT, AllTests) {
    const ket psi = mket({0, 0});
    const ket expected = (mket({0, 0}) + mket({0, 1})) / std::sqrt(2.);
    EXPECT_LT((applyQFT(psi, {1}) - expected).norm(), tests::tol_tight);
    EXPECT_LT((applyQFT(prj(psi), {1}) - prj(expected)).norm(),
              tests::tol_tight);
    EXPECT_LT((applyTFQ(applyQFT(psi, {1}), {1}) - psi).norm(),
              tests::tol_tight);
}

TEST(qpp_applyQFT_inplace, Qubits) {
    const ket psi = 100_ket;
    const ket expected = (000_ket - 001_ket + 100_ket - 101_ket) / 2.;

    ket result = psi;
    applyQFT_inplace(result, {0, 2});
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyQFT_inplace(rho, {0, 2});
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    EXPECT_THROW(applyQFT_inplace(result, {3}), exception::SubsysMismatchDims);
}

TEST(qpp_applyTFQ_inplace, Qubits) {
    const ket psi = 001_ket;
    const ket expected =
        (000_ket - 1_i * 001_ket - 100_ket + 1_i * 101_ket) / 2.;

    ket result = psi;
    applyTFQ_inplace(result, {0, 2});
    EXPECT_LT(norm(result - expected), tests::tol_tight);

    cmat rho = prj(psi);
    applyTFQ_inplace(rho, {0, 2});
    EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);

    EXPECT_THROW(applyTFQ_inplace(result, {0}, 1), exception::DimsInvalid);
}

TEST(qpp_applyTQF, AllTests) {
    const ket psi = mket({0, 1});
    const ket zero = mket({0, 0});
    const ket expected = (mket({0, 0}) + mket({0, 1})) / std::sqrt(2.);
    EXPECT_LT((applyTFQ(zero, {1}) - expected).norm(), tests::tol_tight);
    EXPECT_LT((applyQFT(applyTFQ(psi, {0, 1}), {0, 1}) - psi).norm(),
              tests::tol_tight);
    EXPECT_LT((applyTFQ(applyQFT(prj(psi), {0, 1}), {0, 1}) - prj(psi)).norm(),
              tests::tol_tight);
}

TEST(qpp_choi2kraus, AllTests) {
    const std::vector<cmat> Ks{gt.X};
    const cmat choi = kraus2choi(Ks);
    EXPECT_LT((kraus2super(choi2kraus(choi, 2, 2)) - kraus2super(Ks)).norm(),
              tests::tol_tight);
}

TEST(qpp_choi2kraus, SquareOverload) {
    const ket omega = 00_ket + 11_ket;
    const cmat choi = omega * omega.adjoint();
    const ket psi = (0_ket + 1_i * 1_ket) / std::sqrt(2.);
    const cmat rho = prj(psi);

    const std::vector<cmat> Ks = choi2kraus(choi);
    ASSERT_FALSE(Ks.empty());
    cmat result = cmat::Zero(2, 2);
    for (const auto& K : Ks) {
        ASSERT_EQ(K.rows(), 2);
        ASSERT_EQ(K.cols(), 2);
        result += K * rho * K.adjoint();
    }
    EXPECT_LT(norm(result - rho), tests::tol_tight);
    EXPECT_THROW(choi2kraus(cmat::Identity(3, 3)), exception::DimsInvalid);
}

TEST(qpp_choi2kraus, SquareOverloadSixDimensional) {
    const idx D = 6;
    ket omega = ket::Zero(D * D);
    for (idx i = 0; i < D; ++i) {
        omega(i * D + i) = 1;
    }
    const cmat choi = omega * omega.adjoint();
    const ket psi = ket::Ones(D) / std::sqrt(static_cast<realT>(D));
    const cmat rho = prj(psi);

    const std::vector<cmat> Ks = choi2kraus(choi);
    ASSERT_FALSE(Ks.empty());
    cmat result = cmat::Zero(D, D);
    for (const auto& K : Ks) {
        ASSERT_EQ(K.rows(), D);
        ASSERT_EQ(K.cols(), D);
        result += K * rho * K.adjoint();
    }
    EXPECT_LT(norm(result - rho), tests::tol_tight);
}

TEST(qpp_choi2super, AllTests) {
    const cmat choi = kraus2choi(std::vector<cmat>{gt.X});
    EXPECT_LT(
        (choi2super(choi, 2, 2) - kraus2super(std::vector<cmat>{gt.X})).norm(),
        tests::tol_tight);
}

TEST(qpp_choi2super, SquareOverload) {
    const ket omega = 00_ket + 11_ket;
    const cmat choi = omega * omega.adjoint();
    EXPECT_LT(norm(choi2super(choi) - cmat::Identity(4, 4)), tests::tol_tight);
    EXPECT_THROW(choi2super(cmat::Identity(3, 3)), exception::DimsInvalid);
}

TEST(qpp_choi2super, SquareOverloadSixDimensional) {
    const idx D = 6;
    ket omega = ket::Zero(D * D);
    for (idx i = 0; i < D; ++i) {
        omega(i * D + i) = 1;
    }
    const cmat choi = omega * omega.adjoint();
    EXPECT_LT(norm(choi2super(choi) - cmat::Identity(D * D, D * D)),
              tests::tol_tight);
}

TEST(qpp_kraus2choi, AllTests) {
    const cmat choi = kraus2choi(std::vector<cmat>{gt.Id(2)});
    const ket omega = mket({0, 0}) + mket({1, 1});
    EXPECT_LT((choi - omega * adjoint(omega)).norm(), tests::tol_tight);
}

TEST(qpp_kraus2super, AllTests) {
    EXPECT_LT((kraus2super(std::vector<cmat>{gt.Id(2)}) - cmat::Identity(4, 4))
                  .norm(),
              tests::tol_tight);
}

TEST(qpp_ptrace, Qubits) {
    EXPECT_LT((ptrace(st.b00, {0}) - cmat::Identity(2, 2) / 2.).norm(),
              tests::tol_tight);
    EXPECT_LT((ptrace(mprj({1, 0}), {1}) - mprj({1})).norm(), tests::tol_tight);
}

TEST(qpp_ptrace, Qudits) {
    const ket psi = mket({2, 1}, std::vector<idx>{3, 2});
    EXPECT_LT((ptrace(psi, {0}, {3, 2}) - mprj({1})).norm(), tests::tol_tight);
    EXPECT_LT((ptrace(prj(psi), {1}, {3, 2}) - mprj({2}, 3)).norm(),
              tests::tol_tight);
}

TEST(qpp_ptrace1, Qubits) {
    EXPECT_LT((ptrace1(mprj({1, 0})) - mprj({0})).norm(), tests::tol_tight);
}

TEST(qpp_ptrace1, Qudits) {
    const ket psi = mket({2, 1}, std::vector<idx>{3, 2});
    EXPECT_LT((ptrace1(psi, {3, 2}) - mprj({1})).norm(), tests::tol_tight);
}

TEST(qpp_ptrace2, Qubits) {
    EXPECT_LT((ptrace2(mprj({1, 0})) - mprj({1})).norm(), tests::tol_tight);
}

TEST(qpp_ptrace2, Qudits) {
    const ket psi = mket({2, 1}, std::vector<idx>{3, 2});
    EXPECT_LT((ptrace2(prj(psi), {3, 2}) - mprj({2}, 3)).norm(),
              tests::tol_tight);
}

TEST(qpp_ptranspose, FirstQubitThreeQubits) {
    cmat A(8, 8);
    for (idx i = 0; i < 8; ++i) {
        for (idx j = 0; j < 8; ++j) {
            A(i, j) = static_cast<realT>((8 * i) + j + 1);
        }
    }

    cmat expected(8, 8);
    expected << 1, 2, 3, 4, 33, 34, 35, 36, 9, 10, 11, 12, 41, 42, 43, 44, 17,
        18, 19, 20, 49, 50, 51, 52, 25, 26, 27, 28, 57, 58, 59, 60, 5, 6, 7, 8,
        37, 38, 39, 40, 13, 14, 15, 16, 45, 46, 47, 48, 21, 22, 23, 24, 53, 54,
        55, 56, 29, 30, 31, 32, 61, 62, 63, 64;

    const cmat actual = ptranspose(A, {0});

    EXPECT_TRUE(actual.isApprox(expected, tests::tol_tight));
}

TEST(qpp_ptranspose, Qubits) {
    const cmat rho = prj(st.b00);
    const cmat pt = ptranspose(rho, {1});
    EXPECT_LT((ptranspose(pt, {1}) - rho).norm(), tests::tol_tight);
    EXPECT_GT((pt - rho).norm(), 0.1);
}

TEST(qpp_ptranspose, Qudits) {
    const cmat rho = prj(st.mes(3));
    const cmat pt = ptranspose(rho, {0}, {3, 3});
    EXPECT_LT((ptranspose(pt, {0}, {3, 3}) - rho).norm(), tests::tol_tight);
    EXPECT_NEAR(1, std::real(trace(pt)), tests::tol_tight);
}

TEST(qpp_QFT, AllTests) {
    const ket psi = mket({0, 0});
    const ket expected = ket::Ones(4) / 2.;
    EXPECT_LT((QFT(psi) - expected).norm(), tests::tol_tight);
    EXPECT_LT((QFT(prj(psi)) - prj(expected)).norm(), tests::tol_tight);
    EXPECT_LT((TFQ(QFT(psi)) - psi).norm(), tests::tol_tight);
}

TEST(qpp_QFT_inplace, AllTests) {
    // The output permutation when swap is false reverses the two qudits.
    for (idx d : {idx{2}, idx{3}}) {
        const idx D = d * d;
        const ket psi = mket({0, 1}, d);
        const cmat F = gt.Fd(D);
        const ket transformed = F * psi;

        for (bool swap : {true, false}) {
            ket expected(D);
            for (idx i = 0; i < D; ++i) {
                expected(i) = transformed(swap ? i : (i % d) * d + i / d);
            }

            ket result = psi;
            QFT_inplace(result, d, swap);
            EXPECT_LT(norm(result - expected), tests::tol_tight);

            cmat rho = prj(psi);
            QFT_inplace(rho, d, swap);
            EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);
        }
    }

    ket empty;
    EXPECT_THROW(QFT_inplace(empty), exception::ZeroSize);
}

TEST(qpp_qRAM, AllTests) {
    const ket psi = st.x0;
    const qram data{1, 0};
    const ket expected = (mket({0, 1}) + mket({1, 0})) / std::sqrt(2.);
    EXPECT_LT((qRAM(psi, data, 2) - expected).norm(), tests::tol_tight);
    EXPECT_THROW(qRAM(psi, data, 1), exception::OutOfRange);
}

TEST(qpp_qRAM, InferredDimension) {
    const ket psi = 0.6 * 0_ket + 0.8_i * 1_ket;
    const qram data{2, 0};
    const std::vector<idx> dims{2, 3};
    const ket expected = 0.6 * mket({0, 2}, dims) + 0.8_i * mket({1, 0}, dims);

    EXPECT_LT(norm(qRAM(psi, data) - expected), tests::tol_tight);
    EXPECT_THROW(qRAM(psi, qram{}), exception::ZeroSize);
    EXPECT_THROW(qRAM(psi, qram{0}), exception::DimsInvalid);
}

TEST(qpp_super2choi, AllTests) {
    const cmat super = kraus2super(std::vector<cmat>{gt.X});
    EXPECT_LT((super2choi(super) - kraus2choi(std::vector<cmat>{gt.X})).norm(),
              tests::tol_tight);
}

TEST(qpp_super2kraus, AllTests) {
    const cmat super = kraus2super(std::vector<cmat>{gt.X});
    EXPECT_LT((kraus2super(super2kraus(super)) - super).norm(),
              tests::tol_tight);
}

TEST(qpp_syspermute, Qubits) {
    EXPECT_LT((syspermute(mket({1, 0, 1}), {2, 0, 1}) - mket({1, 1, 0})).norm(),
              tests::tol_tight);
}

TEST(qpp_syspermute, Qudits) {
    const ket psi = mket({2, 1}, std::vector<idx>{3, 2});
    EXPECT_LT(
        (syspermute(psi, {1, 0}, {3, 2}) - mket({1, 2}, std::vector<idx>{2, 3}))
            .norm(),
        tests::tol_tight);
    EXPECT_LT((syspermute(prj(psi), {1, 0}, {3, 2}) -
               mprj({1, 2}, std::vector<idx>{2, 3}))
                  .norm(),
              tests::tol_tight);
}

TEST(qpp_TFQ, AllTests) {
    const ket psi = mket({1, 0});
    const ket zero = mket({0, 0});
    const ket expected = ket::Ones(4) / 2.;
    EXPECT_LT((TFQ(zero) - expected).norm(), tests::tol_tight);
    EXPECT_LT((QFT(TFQ(psi)) - psi).norm(), tests::tol_tight);
    EXPECT_LT((TFQ(QFT(prj(psi))) - prj(psi)).norm(), tests::tol_tight);
}

TEST(qpp_TFQ_inplace, AllTests) {
    // With swap disabled, the reversed input ordering precedes the inverse DFT.
    for (idx d : {idx{2}, idx{3}}) {
        const idx D = d * d;
        const ket psi = mket({0, 1}, d);
        const ket reversed = mket({1, 0}, d);
        const cmat F = gt.Fd(D);

        for (bool swap : {true, false}) {
            const ket expected = F.adjoint() * (swap ? psi : reversed);

            ket result = psi;
            TFQ_inplace(result, d, swap);
            EXPECT_LT(norm(result - expected), tests::tol_tight);

            cmat rho = prj(psi);
            TFQ_inplace(rho, d, swap);
            EXPECT_LT(norm(rho - prj(expected)), tests::tol_tight);
        }
    }

    ket empty;
    EXPECT_THROW(TFQ_inplace(empty), exception::ZeroSize);
}
