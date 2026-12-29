#include <limits>
#include <type_traits>
#include <vector>

#include "gtest/gtest.h"

#include "tests/util.hpp"

#include "qpp/qpp.hpp"

using namespace qpp;

namespace {
template <typename T>
T as_noise_test_state(const ket& psi) {
    if constexpr (std::is_same_v<T, ket>) {
        return psi;
    } else {
        return prj(psi);
    }
}

template <typename T>
void check_noise_and_destructive_measurements() {
    QCircuit qc{3, 2};
    qc.measure(1, 0, true).nop().measure(2, 1, false);
    QubitBitFlipNoise noise{1};
    QNoisyEngineT<T, QubitBitFlipNoise> engine{qc, noise};
    engine.execute(3);

    // All live qudits are flipped before every step, including measurements.
    EXPECT_EQ((std::vector<idx>{1, 1}), engine.get_dits());
    EXPECT_EQ((std::vector<idx>{1}), engine.get_measured_d());
    EXPECT_EQ((std::vector<idx>{0, 2}), engine.get_non_measured_d());
    EXPECT_NEAR(0, norm(engine.get_state() -
                        as_noise_test_state<T>(mket({1, 1}))), tests::tol);
    const auto results = engine.get_noise_results();
    ASSERT_EQ(qc.get_step_count(), results.size());
    EXPECT_EQ(std::vector<idx>(9, 1), results[0]);
    EXPECT_EQ(std::vector<idx>(6, 1), results[1]);
    EXPECT_EQ(std::vector<idx>(6, 1), results[2]);
    EXPECT_EQ(3u, engine.get_stats().get_num_reps());

    // Resetting the noisy engine must clear noise history, even when the
    // accumulated measurement statistics are retained.
    engine.reset(as_noise_test_state<T>(mket({0, 0, 0})), false);
    EXPECT_EQ(3u, engine.get_stats().get_num_reps());
    for (const auto& row : engine.get_noise_results()) {
        EXPECT_TRUE(row.empty());
    }
}

template <typename T>
void check_invalid_iterator() {
    QCircuit qc{1};
    qc.nop();
    QCircuit other{1};
    other.nop().nop();
    QubitBitFlipNoise noise{1};
    QNoisyEngineT<T, QubitBitFlipNoise> engine{qc, noise};

    auto foreign = other.begin();
    auto foreign_later = ++foreign;
    foreign = other.begin();
    auto end = qc.end();
    QCircuit::iterator unassigned;
    QCircuit::iterator invalid_pos{&qc, std::numeric_limits<idx>::max()};

    // Invalid iterators must be rejected before any state, noise history,
    // or random-number generator is modified.
    const auto rng_before = RandomDevices::get_instance().get_prng();
    for (auto it : {foreign, foreign_later, end, unassigned, invalid_pos}) {
        EXPECT_THROW(engine.execute(it), exception::InvalidIterator);
        EXPECT_NEAR(0, norm(engine.get_state() -
                            as_noise_test_state<T>(st.z0)), tests::tol_tight);
        ASSERT_EQ(1u, engine.get_noise_results().size());
        EXPECT_TRUE(engine.get_noise_results()[0].empty());
        EXPECT_TRUE(RandomDevices::get_instance().get_prng() == rng_before);
    }

    auto valid = qc.begin();
    engine.execute(valid);
    EXPECT_NEAR(0, norm(engine.get_state() -
                        as_noise_test_state<T>(st.z1)), tests::tol_tight);
}

template <typename T>
void check_invalid_conditional() {
    QCircuit qc{1, 1};
    qc.cond_if([](auto dits) { return dits[0] == 0; }).nop();
    QubitBitFlipNoise noise{1};
    QNoisyEngineT<T, QubitBitFlipNoise> engine{qc, noise};
    const auto rng_before = RandomDevices::get_instance().get_prng();
    auto it = qc.begin();
    EXPECT_THROW(engine.execute(it), exception::InvalidConditional);
    EXPECT_THROW(engine.execute(2), exception::InvalidConditional);
    EXPECT_NEAR(0, norm(engine.get_state() -
                        as_noise_test_state<T>(st.z0)), tests::tol_tight);
    for (const auto& row : engine.get_noise_results()) {
        EXPECT_TRUE(row.empty());
    }
    EXPECT_TRUE(RandomDevices::get_instance().get_prng() == rng_before);
}
} // namespace

TEST(qpp_QNoisyEngineT_execute, DestructiveMeasurementsAndNoiseHistory) {
    check_noise_and_destructive_measurements<ket>();
    check_noise_and_destructive_measurements<cmat>();
}

TEST(qpp_QNoisyEngineT_execute, InvalidIteratorPreservesState) {
    check_invalid_iterator<ket>();
    check_invalid_iterator<cmat>();
}

TEST(qpp_QNoisyEngineT_execute, InvalidConditionalPreservesState) {
    check_invalid_conditional<ket>();
    check_invalid_conditional<cmat>();
}

TEST(qpp_QNoisyEngineT_execute, NoLiveQudits) {
    QCircuit qc{2, 2};
    qc.measure_all(0, true).nop();
    QubitBitFlipNoise noise{1};
    QNoisyEngine engine{qc, noise};
    engine.execute(2);
    EXPECT_EQ((std::vector<idx>{1, 1}), engine.get_dits());
    EXPECT_TRUE(engine.get_non_measured_d().empty());

    const auto results = engine.get_noise_results();
    ASSERT_EQ(2u, results.size());
    EXPECT_EQ(std::vector<idx>(4, 1), results[0]);
    EXPECT_TRUE(results[1].empty());
}

TEST(qpp_QNoisyEngineT_execute, AppendedSteps) {
    QCircuit qc{1};
    qc.nop();
    QubitBitFlipNoise noise{1};
    QNoisyEngine engine{qc, noise};
    qc.nop();
    engine.execute();
    EXPECT_NEAR(0, norm(engine.get_state() - st.z0), tests::tol_tight);
    EXPECT_EQ((std::vector<std::vector<idx>>{{1}, {1}}),
              engine.get_noise_results());
}

TEST(qpp_QNoisyEngineT_execute, EmptyCircuitAndZeroRepetitions) {
    QCircuit qc{1};
    QubitBitFlipNoise noise{1};
    QNoisyEngine engine{qc, noise};
    engine.execute(3);
    EXPECT_TRUE(engine.get_noise_results().empty());
    EXPECT_NEAR(0, norm(engine.get_state() - st.z0), tests::tol_tight);
    EXPECT_THROW(engine.execute(0), exception::OutOfRange);
    if constexpr (std::is_signed_v<idx>) {
        EXPECT_THROW(engine.execute(static_cast<idx>(-1)),
                     exception::OutOfRange);
    }
}
