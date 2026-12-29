#include "gtest/gtest.h"

#include "tests/util.hpp"

#include "qpp/qpp.hpp"

using namespace qpp;

namespace {
struct RestorePRNG {
    std::mt19937& prng = RandomDevices::get_instance().get_prng();
    std::mt19937 saved = prng;

    ~RestorePRNG() { prng = saved; }
};

template <typename T>
T as_state(const ket& psi) {
    if constexpr (std::is_same_v<T, ket>) {
        return psi;
    } else {
        return prj(psi);
    }
}

template <typename T>
void check_sampled_outcomes(const T& initial_state, bool ensure) {
    QCircuit qc{2, 2};
    qc.measure(0, 0, false).post_select(1, 1, 1, false);

    constexpr idx reps = 20;
    constexpr idx max_attempts = 3;

    RestorePRNG restore;
    auto& prng = restore.prng;

    // Predict the entire sequence of accepted samples using the same PRNG
    // and retry policy. Reconstruction must not draw any extra random values
    for (unsigned seed = 0; seed < 16; ++seed) {
        SCOPED_TRACE(seed);
        SCOPED_TRACE(ensure);
        prng.seed(seed);

        std::map<std::vector<idx>, idx> expected_stats;
        std::optional<std::vector<idx>> first;
        for (idx rep = 0; rep < reps; ++rep) {
            for (idx attempt = 0; attempt < (ensure ? max_attempts : 1);
                 ++attempt) {
                auto [outcome, probability] = sample(initial_state, {0, 1}, 2);
                if (outcome[1] == 1) {
                    if (!first) {
                        first = outcome;
                    }
                    ++expected_stats[outcome];
                    break;
                }
            }
        }
        const auto expected_prng = prng;

        prng.seed(seed);
        QEngineT<T> engine{qc};
        engine.set_state(initial_state)
            .set_ensure_post_selection(ensure)
            .set_max_post_selection_reps(max_attempts)
            .execute(reps);

        EXPECT_TRUE(prng == expected_prng);
        EXPECT_EQ(engine.get_ensure_post_selection(), ensure);
        EXPECT_EQ(engine.get_max_post_selection_reps(), max_attempts);
        EXPECT_EQ(engine.get_stats().data(), expected_stats);
        EXPECT_EQ(engine.post_select_ok(), first.has_value());
        if (first) {
            EXPECT_EQ(engine.get_dits(), *first);
            EXPECT_NEAR(0, norm(engine.get_state() - as_state<T>(mket(*first))),
                        tests::tol);
            const auto probs = engine.get_probs();
            EXPECT_NEAR(realT{0.5}, probs[0] * probs[1], tests::tol);
        } else {
            EXPECT_NEAR(0, norm(engine.get_state() - initial_state),
                        tests::tol);
        }
    }
}

template <typename T>
void check_destructive_qutrits() {
    // Measure qudits in non-monotonic order, shrink the quantum state, and
    // subsequently measure using original qudit labels
    QCircuit qc{4, 4, 3};
    qc.measure({3, 0}, 0, true).post_select(2, 2, 2, true).measure(1, 3, false);

    const ket psi =
        (mket({0, 1, 0, 0}, 3) + mket({2, 1, 2, 2}, 3)) / std::sqrt(realT{2});
    RestorePRNG restore;
    restore.prng.seed(1234);
    QEngineT<T> engine{qc};
    engine.set_state(as_state<T>(psi))
        .set_ensure_post_selection(true)
        .set_max_post_selection_reps(16)
        .execute(32);

    ASSERT_TRUE(engine.post_select_ok());
    const std::vector<idx> expected{2, 2, 2, 1};
    EXPECT_EQ(engine.get_dits(), expected);
    EXPECT_EQ(engine.get_measured_d(), (std::vector<idx>{0, 2, 3}));
    EXPECT_EQ(engine.get_non_measured_d(), (std::vector<idx>{1}));
    EXPECT_NEAR(0, norm(engine.get_state() - as_state<T>(mket({1}, 3))),
                tests::tol);
    EXPECT_EQ(engine.get_stats().get_num_outcomes(), 1);
    const auto probs = engine.get_probs();
    EXPECT_NEAR(realT{0.5}, probs[0] * probs[1] * probs[2] * probs[3],
                tests::tol);
}

template <typename T>
void check_repeated_measurement() {
    QCircuit qc{1, 1};
    qc.measure(0, 0, false).post_select(0, 1, 0, false);
    RestorePRNG restore;
    restore.prng.seed(42);
    QEngineT<T> engine{qc};
    engine.set_state(as_state<T>(st.plus()))
        .set_ensure_post_selection(true)
        .set_max_post_selection_reps(16)
        .execute(32);
    ASSERT_TRUE(engine.post_select_ok());
    EXPECT_EQ(engine.get_dits(), (std::vector<idx>{1}));
    EXPECT_NEAR(0, norm(engine.get_state() - as_state<T>(st.z1)), tests::tol);

    // An ordinary single execution must not reuse an earlier accepted sample
    engine.set_state(as_state<T>(st.z0))
        .set_ensure_post_selection(false)
        .reset_stats()
        .execute();
    EXPECT_FALSE(engine.post_select_ok());
    EXPECT_EQ(engine.get_stats().get_num_reps(), 0);
    EXPECT_EQ(engine.get_dit(0), 0);
}

template <typename T>
void check_overwritten_post_selection() {
    // An overwritten classical dit must not remove the post-selection
    // constraint on the original qudit
    QCircuit qc{2, 1};
    qc.post_select(0, 1, 0, false).measure(1, 0, false);
    QEngineT<T> engine{qc};
    engine.set_ensure_post_selection(true)
        .set_max_post_selection_reps(2)
        .execute(5);
    EXPECT_FALSE(engine.post_select_ok());
    EXPECT_EQ(engine.get_stats().get_num_reps(), 0);
    EXPECT_EQ(engine.get_max_post_selection_reps(), 2);
}

template <typename T>
void check_forced_measurement() {
    const auto initial_state = as_state<T>(st.b00);
    const std::vector<idx> results{1, 1};
    const std::vector<idx> dims{2, 2};
    auto [outcomes, probs, state] = internal::measure_seq_impl(
        initial_state, {1, 0}, dims, false, &results);
    EXPECT_EQ(outcomes, results);
    EXPECT_NEAR(0, norm(state - as_state<T>(mket({1, 1}))), tests::tol);
    EXPECT_NEAR(realT{0.5}, probs[0] * probs[1], tests::tol);

    const std::vector<idx> impossible{0, 1};
    EXPECT_THROW(internal::measure_seq_impl(initial_state, {0, 1}, dims, true,
                                            &impossible),
                 exception::CustomException);
    const std::vector<idx> invalid{2, 0};
    EXPECT_THROW(
        internal::measure_seq_impl(initial_state, {0, 1}, dims, true, &invalid),
        exception::OutOfRange);
    const std::vector<idx> wrong_size{0};
    EXPECT_THROW(internal::measure_seq_impl(initial_state, {0, 1}, dims, true,
                                            &wrong_size),
                 exception::SizeMismatch);
}
} // namespace

TEST(qpp_QEngineT_sampling, CorrelatedPostSelectionKet) {
    check_sampled_outcomes<ket>(st.b00, false);
    check_sampled_outcomes<ket>(st.b00, true);
}

TEST(qpp_QEngineT_sampling, CorrelatedPostSelectionDensity) {
    check_sampled_outcomes<cmat>(prj(st.b00), false);
    check_sampled_outcomes<cmat>(prj(st.b00), true);
    const cmat mixed = (mprj({0, 0}) + mprj({1, 1})) / realT{2};
    check_sampled_outcomes<cmat>(mixed, true);
}

TEST(qpp_QEngineT_sampling, DestructiveQutrits) {
    check_destructive_qutrits<ket>();
    check_destructive_qutrits<cmat>();
}

TEST(qpp_QEngineT_sampling, RepeatedMeasurement) {
    check_repeated_measurement<ket>();
    check_repeated_measurement<cmat>();
}

TEST(qpp_QEngineT_sampling, OverwrittenPostSelection) {
    check_overwritten_post_selection<ket>();
    check_overwritten_post_selection<cmat>();
}

TEST(qpp_measure_seq_impl, PrescribedOutcomes) {
    check_forced_measurement<ket>();
    check_forced_measurement<cmat>();
}
