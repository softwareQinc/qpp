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
 * @file qpp/classes/qengine.hpp
 * @brief Quantum engines
 */

#ifndef QPP_CLASSES_QENGINE_HPP_
#define QPP_CLASSES_QENGINE_HPP_

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <ostream>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "qpp/input_output.hpp"
#include "qpp/instruments.hpp"
#include "qpp/operations.hpp"
#include "qpp/types.hpp"

#include "qpp/classes/qbase_engine.hpp"
#include "qpp/classes/qcircuit.hpp"

#include "qpp/internal/classes/qcircuit_gate_step.hpp"
#include "qpp/internal/classes/qcircuit_measurement_step.hpp"
#include "qpp/internal/classes/qengine_state.hpp"
#include "qpp/internal/classes/qengine_statistics.hpp"

namespace qpp {
/**
 * @class qpp::QEngineT
 * @brief Quantum engine, executes qpp::QCircuit
 * @see qpp::QNoisyEngineT, qpp::QCircuit
 *
 * @note When interfacing with OpenQASM, the classical dits/registers are
 * evaluated in little-endian order, with  the least significant bit being
 * stored first. For example, [1,0,0] is interpreted as 1 (and not 4).
 * See https://github.com/softwareQinc/qpp/issues/75 for more details.
 *
 * @tparam T Engine's state underlying type, qpp::ket or qpp::cmat
 */
template <typename T>
class QEngineT : public QBaseEngine<T, QCircuit> {
    /**
     * @brief Compute the position of the first
     * measurement/discard/reset/runtime step
     * @see qpp::internal::canonical_form()
     *
     * @param steps Vector of qpp::QCircuit::iterator
     * @return Position of the first measurement/discard/reset/runtime step
     */
    idx compute_optimize_up_to_pos_(
        const std::vector<QCircuit::iterator>& steps) const {
        // find the position of the first
        // measurement/reset/discard/runtime step
        const auto it =
            std::find_if(steps.begin(), steps.end(), [](const auto& elem) {
                return internal::is_measurement(elem) ||
                       internal::is_discard(elem) || internal::is_reset(elem) ||
                       internal::is_runtime_step(elem);
            });

        return static_cast<idx>(std::distance(steps.begin(), it));
    }

    /**
     * @brief Returns pair of (bool, idx), first true if the canonical form of
     * the circuit can be sampled from, second denoting the position of the
     * first measurement/reset/discard/runtime step
     * @see qpp::internal::canonical_form()
     *
     * @note The circuit is expected to be in canonical form
     *
     * @note A circuit can be sampled from if and only if its canonical form
     * has only projective measurements (including post-selection) after the
     * first measurement/reset/discard/runtime step. In other words, it's of
     * the form [Gate step(s)] * [Projective measurements step(s)].
     *
     *
     * @param steps Vector of qpp::QCircuit::iterator
     * @return Pair of (bool, idx), first true if the canonical form of the
     * circuit can be sampled from, second denoting the position of the first
     * measurement/reset/discard/runtime step
     */
    std::pair<bool, idx>
    can_sample_from_(const std::vector<QCircuit::iterator>& steps) const {

        // in the following, we will partition the circuit as
        // [0 ... optimize_up_to_pos ... end)

        // find the position of the first
        // measurement/reset/discard/runtime step
        const idx optimize_up_to_pos = compute_optimize_up_to_pos_(steps);

        // decide if we can sample (every step after optimize_up_to_pos
        // must be a projective measurement, excluding discarding)
        const bool can_sample = std::all_of(
            std::next(steps.begin(), optimize_up_to_pos), steps.end(),
            [](const auto& step) {
                return internal::is_projective_measurement(step);
            });

        return {can_sample, optimize_up_to_pos};
    }

    /**
     * @brief Builds internal maps used for sampling projective measurements
     *
     * @param steps Vector of qpp::QCircuit::iterator
     * @param pos Index from where the execution starts; from this index
     * further, all steps are assumed to be projective measurements (including
     * post-selection)
     * @param[out] c_q Records the c <- q map (last write to each classical dit)
     * @param[out] q_ps_val Records the q <- ps_val map
     * @param[out] q_m Qudits that were measured projectively, including
     * post-selected
     * @return Pair of (bool, bool), first representing whether at least one
     * qudit was measured, and second representing whether post-selected values
     * are compatible (e.g., post-select 0 followed by post-select 1 is
     * incompatible)
     */
    std::pair<bool, bool>
    build_sampling_maps_(const std::vector<QCircuit::iterator>& steps, idx pos,
                         std::map<idx, idx>& c_q,
                         std::map<idx, idx>& q_ps_val,
                         std::set<idx>& q_m) const {
        for (idx i = pos; i < static_cast<idx>(steps.size()); ++i) {
            const auto step = steps[i]->get_step();
            const auto* measurement =
                std::get_if<internal::QCircuitMeasurementStep>(&step);
            if (!measurement ||
                !internal::is_projective_measurement(*measurement)) {
                continue;
            }

            const bool post_select =
                internal::is_projective_post_selection(*measurement);

            for (idx q = 0;
                 q < static_cast<idx>(measurement->target_.size()); ++q) {
                const idx target = measurement->target_[q];
                q_m.emplace(target);
                c_q[measurement->c_reg_ + q] = target;

                // build the q <- ps_val map
                if (post_select) {
                    const idx ps_val = measurement->ps_vals_.value()[q];
                    // insert if not exists; otherwise ensure compatibility
                    const auto [it, inserted] =
                        q_ps_val.emplace(target, ps_val);
                    if (!inserted && it->second != ps_val) {
                        // post-selection is incompatible
                        return {true, false};
                    }
                }
            }
        }

        return {!q_m.empty(), true};
    }

    /**
     * @brief Temporarily overrides a value and restores it on scope exit
     *
     * @tparam U Type of the value
     */
    template <typename U>
    struct ScopedOverride_ {
        U& value_;
        U original_;

        ScopedOverride_(U& value, U replacement)
            : value_{value},
              original_{std::exchange(value, std::move(replacement))} {}

        ScopedOverride_(const ScopedOverride_&) = delete;
        ScopedOverride_& operator=(const ScopedOverride_&) = delete;

        ~ScopedOverride_() { value_ = std::move(original_); }
    };

    // Nonempty only while reconstructing an accepted sample. Indexed by
    // original qudit index, before any destructive measurements.
    std::vector<idx> sampled_outcomes_{};

    /**
     * @brief Attempts post-selection according to the configured retry policy
     *
     * @tparam F Callable type returning whether post-selection succeeded
     * @param attempt Callable performing one attempt
     * @return True on success, false if no attempt succeeds
     */
    template <typename F>
    bool try_post_selection_(F attempt) {
        for (idx rep = 1;; ++rep) {
            if (attempt()) {
                return true;
            }

            if (!qeng_st_.ensure_post_selection_ ||
                rep >= qeng_st_.max_post_selection_reps_) {
                qeng_st_.post_select_ok_ = false;
                return false;
            }
        }
    }

    /**
     * @brief Repeatedly attempts a measurement until its post-selection
     * condition is satisfied or the retry limit is reached
     *
     * @tparam F Callable type returning whether the measurement attempt
     * satisfies the post-selection condition
     * @param attempt_measurement Callable performing a measurement attempt
     * @return True if the measurement result should be committed, false if
     * post-selection is enforced and the retry limit is reached without success
     */
    template <typename F>
    bool retry_measurement_(F attempt_measurement) {
        return try_post_selection_(std::move(attempt_measurement)) ||
               !qeng_st_.ensure_post_selection_;
    }

  protected:
    internal::QEngineState<T> qeng_st_; ///< current state of the engine
    internal::QEngineStatistics
        stats_{}; ///< measurement statistics for multiple runs

    /**
     * @brief Executes once a contiguous sequence of circuit steps
     *
     * Executes the steps in \a steps starting at index \a pos until the end of
     * the sequence. The executed block may include quantum operations,
     * projective measurements, and runtime-dependent steps such as conditional
     * jumps.
     *
     * If \a ensure_post_selection is true, the engine temporarily enables
     * post-selection enforcement during execution. In that case, measurements
     * with post-selection are internally retried according to the engine's
     * configured retry policy (see
     * qpp::QEngineT::set_max_post_selection_reps()). If a post-selection
     * condition ultimately fails, execution stops immediately. Post-selection
     * success is therefore not guaranteed; use qpp::QEngineT::post_select_ok()
     * to check the outcome.
     *
     * If at least one measurement step is executed and no early termination
     * occurs, the measurement statistics are updated with the resulting
     * classical outcomes.
     *
     * @param steps Vector of qpp::QCircuit::iterator representing the circuit
     * steps to execute
     * @param pos Starting index in \a steps from which execution begins
     * @param ensure_post_selection If true, temporarily enables post-selection
     * retries during execution
     */
    void execute_steps_once_(std::vector<QCircuit::iterator>& steps, idx pos,
                             bool ensure_post_selection) {
        if (pos >= static_cast<idx>(steps.size())) {
            return;
        }

        // temporarily enable post-selection enforcement, restoring it on exit
        std::optional<ScopedOverride_<bool>> restore_flag;
        if (ensure_post_selection) {
            restore_flag.emplace(qeng_st_.ensure_post_selection_, true);
        }

        bool measured = false;
        auto execute_step = [&](auto& it) {
            measured |= internal::is_measurement(it);
            this->execute(it);
            // post-selection failed, stop executing
            return qeng_st_.post_select_ok_;
        };

        // execute with jumps (conditionals)
        if (this->qc_ptr_->has_runtime_steps()) {
            for (auto it = steps[pos];
                 it.get_ip() < static_cast<idx>(steps.size()); ++it) {
                if (!execute_step(it)) {
                    return;
                }
            }
        }
        // execute serially
        else {
            for (idx i = pos; i < static_cast<idx>(steps.size()); ++i) {
                if (!execute_step(steps[i])) {
                    return;
                }
            }
        }

        // at least one qudit was measured
        if (measured) {
            ++stats_.data()[qeng_st_.dits_];
        }
    }

    /**
     * @brief Executes a contiguous sequence of circuit steps with possible
     * post-selection, repeating the execution up to \a reps times
     *
     * Each repetition performs a full state-vector update starting from the
     * same initial engine state. If a repetition yields a successful
     * post-selection, the corresponding engine state is saved. After all
     * repetitions, the engine state is set to the first successful
     * post-selection trajectory, if one was found.
     *
     * @note Post-selection success is not guaranteed. If all repetitions fail,
     * the engine state corresponds to the final attempt and
     * qpp::QEngineT::post_select_ok() will return false.
     *
     * @param steps Vector of qpp::QCircuit::iterator
     * @param pos Index from where the execution starts
     * @param reps Number of repetitions
     */
    void execute_steps_with_postselection_retries_(
        std::vector<QCircuit::iterator>& steps, idx pos, idx reps) {
        if (pos >= static_cast<idx>(steps.size()) || reps == 0) {
            return;
        }
        if (reps == 1) {
            execute_steps_once_(steps, pos, qeng_st_.ensure_post_selection_);
            return;
        }

        // save the engine state
        const auto engine_state_copy = qeng_st_;

        // save the first successful post-selection engine state, if any
        std::optional<internal::QEngineState<T>> engine_state_ps_ok;
        for (idx rep = 0; rep < reps; ++rep) {
            execute_steps_once_(steps, pos, qeng_st_.ensure_post_selection_);
            // save the first successful post-selection engine state
            if (post_select_ok() && !engine_state_ps_ok) {
                engine_state_ps_ok.emplace(qeng_st_);
            }
            // if not last rep, restore the engine state for the next run
            if (rep + 1 < reps) {
                qeng_st_ = engine_state_copy;
            }
        }

        // restore the engine state to the first successful post-selection
        // engine state
        if (engine_state_ps_ok) {
            qeng_st_ = *engine_state_ps_ok;
        }
    }

    /**
     * @brief Samples a contiguous sequence of projective measurement steps
     * while enforcing post-selection constraints
     *
     * From \a pos onward, all circuit steps are assumed to be projective
     * measurements, including post-selection steps. Measurement outcomes are
     * sampled from the current quantum state up to \a reps times to gather
     * statistics. Samples that violate post-selection constraints are
     * discarded and, if post-selection enforcement is enabled, may be retried
     * according to the engine's configured retry limit.
     *
     * Upon the first successful sample, the measurement steps are executed
     * once with the sampled outcomes prescribed, deterministically collapsing
     * the quantum state along that trajectory. Subsequent successful samples
     * update only the measurement statistics. If at least one successful
     * sample is found, the engine state is set to that first successful
     * trajectory.
     *
     * @note Post-selection success is not guaranteed. If no successful sample
     * is found, qpp::QEngineT::post_select_ok() will return false.
     *
     * @param steps Vector of qpp::QCircuit::iterator
     * @param pos Index from which execution starts; from this index onward all
     * steps are assumed to be projective measurements (including
     * post-selection)
     * @param reps Number of sampling repetitions
     */
    void execute_measurement_steps_with_sampling_and_postselection_retries_(
        std::vector<QCircuit::iterator>& steps, idx pos, idx reps) {
        std::map<idx, idx> c_q;      // records the c <- q map
        std::map<idx, idx> q_ps_val; // records the q <- ps_val map
        std::set<idx> q_m;          // qudits that were measured projectively,
                                    // including post-selected

        const auto [measured, post_select_compatible] =
            build_sampling_maps_(steps, pos, c_q, q_ps_val, q_m);

        if (!post_select_compatible) {
            qeng_st_.post_select_ok_ = false;
            return;
        }
        if (!measured) {
            return;
        }

        // build the vector of measured qudits that we must sample from,
        // including qudits whose measurement dits were subsequently overwritten
        const std::vector<idx> sample_from(q_m.begin(), q_m.end());
        auto sample_index = [&](idx qudit) {
            const auto it =
                std::lower_bound(sample_from.begin(), sample_from.end(), qudit);
            assert(it != sample_from.end() && *it == qudit);
            return static_cast<idx>(std::distance(sample_from.begin(), it));
        };

        std::vector<std::pair<idx, idx>> sample_to_dit;
        sample_to_dit.reserve(c_q.size());
        for (const auto& [dit, qudit] : c_q) {
            sample_to_dit.emplace_back(dit, sample_index(qudit));
        }

        // precompute the post-selection constraints in sample coordinates
        std::vector<std::pair<idx, idx>> constraints;
        constraints.reserve(q_ps_val.size());
        for (const auto& [qudit, value] : q_ps_val) {
            constraints.emplace_back(sample_index(qudit), value);
        }

        // save the quantum state, as sampling always starts from the same state
        const T initial_state = qeng_st_.qstate_;
        const idx d = this->qc_ptr_->get_d();

        bool found_successful_rep = false;
        for (idx rep = 0; rep < reps; ++rep) {
            std::vector<idx> sample_result_restricted_support;
            if (!try_post_selection_([&] {
                    // sample from the quantum state
                    std::tie(sample_result_restricted_support, std::ignore) =
                        sample(initial_state, sample_from, d);

                    // make sure post-selected qudits agree on their values
                    return std::all_of(
                        constraints.begin(), constraints.end(),
                        [&](const auto& constraint) {
                            return sample_result_restricted_support[
                                       constraint.first] == constraint.second;
                        });
                })) {
                continue;
            }

            qeng_st_.post_select_ok_ = true;

            // reconstruct the first successful trajectory using the actual
            // sampled outcomes, rather than independently re-measuring
            if (!found_successful_rep) {
                std::vector<idx> outcomes(this->qc_ptr_->get_nq());
                for (idx i = 0; i < static_cast<idx>(sample_from.size()); ++i) {
                    outcomes[sample_from[i]] =
                        sample_result_restricted_support[i];
                }

                const ScopedOverride_<std::vector<idx>> restore_outcomes(
                    sampled_outcomes_, std::move(outcomes));
                execute_steps_once_(steps, pos, true);
                if (!post_select_ok()) {
                    return;
                }
                found_successful_rep = true;
            } else {
                // extend sample_result to full support
                auto sample_result = get_dits();
                for (const auto& [dit, sample_idx] : sample_to_dit) {
                    sample_result[dit] =
                        sample_result_restricted_support[sample_idx];
                }
                ++stats_.data()[std::move(sample_result)];
            }
        }

        // the engine state already corresponds to the first successful
        // trajectory; only the post-selection flag may have changed
        qeng_st_.post_select_ok_ = found_successful_rep;
    }

    /**
     * @brief Marks qudit \a i as measured then re-label accordingly the
     * remaining non-measured qudits
     *
     * @param i Qudit index
     */
    void set_measured_destructively_(idx i) {
        static constexpr char func_name[] = "qpp::QEngineT::set_measured_()";

        // EXCEPTION CHECKS
        if (was_measured_d(i)) {
            throw exception::QuditAlreadyMeasured(func_name, "i");
        }
        // END EXCEPTION CHECKS
        qeng_st_.subsys_[i] = std::numeric_limits<idx>::max(); // set qudit i to
                                                               // measured state
        for (idx m = i; m < this->qc_ptr_->get_nq(); ++m) {
            if (!was_measured_d(m)) {
                --qeng_st_.subsys_[m];
            }
        }
    }

    // giving a vector of non-measured qudits, get their relative position
    // w.r.t. the measured qudits
    /**
     * @brief Giving a vector \a v of non-measured qudits, gets their
     * relative position with respect to the measured qudits
     *
     * @param v Vector of non-measured qudit indexes
     * @return Vector of qudit indexes
     */
    std::vector<idx> get_relative_pos_(std::vector<idx> v) {
        static constexpr char func_name[] =
            "qpp::QEngineT::get_relative_pos_()";

        for (idx& i : v) {
            // EXCEPTION CHECKS
            if (was_measured_d(i)) {
                throw exception::QuditAlreadyMeasured(func_name, "v[i]");
            }
            // END EXCEPTION CHECKS

            i = qeng_st_.subsys_[i];
        }
        return v;
    }

    /**
     * @brief Executes qpp::internal::QCircuitGateStep
     *
     * @param gate_step Instance of qpp::internal::QCircuitGateStep
     */
    virtual void visit_gate_step_(const internal::QCircuitGateStep& gate_step) {
        using GType = internal::QCircuitGateStep::Type;
        const auto type = gate_step.gate_type_;
        if (type == GType::NONE) {
            return;
        }

        const auto target = get_relative_pos_(gate_step.target_);
        const idx d = this->qc_ptr_->get_d();
        const auto& U =
            this->qc_ptr_->get_cmat_hash_tbl().at(gate_step.gate_hash_);

        auto apply_gate = [&](const cmat& A, bool fan) {
            if (fan) {
                for (idx qudit : target) {
                    apply_inplace(qeng_st_.qstate_, A, {qudit}, d);
                }
            } else {
                apply_inplace(qeng_st_.qstate_, A, target, d);
            }
        };

        switch (type) {
            // regular gate
            case GType::SINGLE:
            case GType::TWO:
            case GType::THREE:
            case GType::JOINT:
            case GType::FAN:
                apply_gate(U, type == GType::FAN);
                break;

            // controlled gate
            case GType::CTRL:
            case GType::CTRL_FAN: {
                const auto ctrl =
                    get_relative_pos_(gate_step.ctrl_.value());
                if (type == GType::CTRL_FAN) {
                    applyCTRL_fan_inplace(qeng_st_.qstate_, U, ctrl, target,
                                          d, gate_step.shift_);
                } else {
                    applyCTRL_inplace(qeng_st_.qstate_, U, ctrl, target,
                                      d, gate_step.shift_);
                }
                break;
            }

            // classically-controlled gate
            case GType::cCTRL:
            case GType::cCTRL_FAN: {
                const auto& ctrl = gate_step.ctrl_.value();
                const auto& shift = gate_step.shift_;

                auto effective_dit = [&](idx i) -> idx {
                    const idx value = qeng_st_.dits_[ctrl[i]];
                    return shift ? (value + (*shift)[i]) % d : value;
                };

                const idx exponent = effective_dit(0);
                for (idx i = 1; i < static_cast<idx>(ctrl.size()); ++i) {
                    if (effective_dit(i) != exponent) {
                        return;
                    }
                }

                apply_gate(powm(U, exponent), type == GType::cCTRL_FAN);
                break;
            }
            case GType::NONE:
                break;
        }
    }

    /**
     * @brief Executes qpp::internal::QCircuitMeasurementStep
     *
     * @param step Instance of qpp::internal::QCircuitMeasurementStep
     */
    virtual void
    visit_measurement_step_(const internal::QCircuitMeasurementStep& step) {
        const auto target = get_relative_pos_(step.target_);
        const idx d = this->qc_ptr_->get_d();
        const bool destructive = internal::is_destructive_measurement(step);
        const bool post_select = internal::is_post_selection(step);
        const idx c_reg = step.c_reg_;

        // Computational-basis measurements
        if (internal::is_projective_measurement(step)) {
            std::vector<idx> results;
            std::vector<realT> probs;
            T state;

            if (!sampled_outcomes_.empty()) {
                // Reconstruct an accepted sample without drawing new outcomes.
                // Use the original qudit labels, even after destructive
                // measurements have changed their relative positions.
                results.reserve(step.target_.size());
                for (idx t : step.target_) {
                    results.emplace_back(sampled_outcomes_[t]);
                }
                const idx n = internal::get_num_subsys(
                    static_cast<idx>(qeng_st_.qstate_.rows()), d);
                std::tie(std::ignore, probs, state) =
                    internal::measure_seq_impl(qeng_st_.qstate_, target,
                                               std::vector<idx>(n, d),
                                               destructive, &results);
            } else if (!retry_measurement_([&] {
                           std::tie(results, probs, state) =
                               measure_seq(qeng_st_.qstate_, target, d,
                                           destructive);

                           return !post_select ||
                                  results == step.ps_vals_.value();
                       })) {
                return;
            }

            qeng_st_.qstate_ = std::move(state);

            std::copy(results.begin(), results.end(),
                      std::next(qeng_st_.dits_.begin(), c_reg));
            std::copy(probs.begin(), probs.end(),
                      std::next(qeng_st_.probs_.begin(), c_reg));
        }

        // Arbitrary-basis measurements
        else if (internal::is_measurement(step)) {
            const auto& V =
                this->qc_ptr_->get_cmat_hash_tbl().at(step.mats_hash_[0]);

            idx result = 0;
            std::vector<realT> probs;
            std::vector<T> states;

            if (!retry_measurement_([&] {
                    std::tie(result, probs, states) =
                        measure(qeng_st_.qstate_, V, target, d, destructive);

                    return !post_select || result == step.ps_vals_.value()[0];
                })) {
                return;
            }

            qeng_st_.qstate_ = std::move(states[result]);
            qeng_st_.dits_[c_reg] = result;
            qeng_st_.probs_[c_reg] = probs[result];
        }

        // Reset
        else if (internal::is_reset(step)) {
            qeng_st_.qstate_ = qpp::reset(qeng_st_.qstate_, target, d);
            return;
        }

        // Discard
        else if (internal::is_discard(step)) {
            std::tie(std::ignore, std::ignore, qeng_st_.qstate_) =
                measure_seq(qeng_st_.qstate_, target, d);
        } else {
            return;
        }

        // Common bookkeeping for destructive measurements
        if (destructive) {
            for (idx t : step.target_) {
                set_measured_destructively_(t);
            }
        }
    }

    /**
     * @brief Executes qpp::internal::QCircuitRuntimeStep
     *
     * @param runtime_step Instance of qpp::internal::QCircuitRuntimeStep
     * @param it Iterator pointing to the step to be executed
     *
     */
    virtual void
    visit_runtime_step_(const internal::QCircuitRuntimeStep& runtime_step,
                        QCircuitTraits<QCircuit>::iterator_type& it) {
        using Type = internal::QCircuitRuntimeStep::Type;
        const auto& ctx = runtime_step.ctx_;

        // build the dits arg for lambda
        auto make_labels = [&] {
            std::vector<idx> labels(qeng_st_.dits_.size());
            std::iota(labels.begin(), labels.end(), idx{0});
            return ctx.restore_dits_from_dit_ctx(std::move(labels));
        };

        // evaluate the conditional if/while runtime expression
        auto evaluate_predicate = [&] {
            if (!ctx.start_expr) {
                return true;
            }
            return ctx.start_expr->second(
                internal::const_proxy_to_engine_dits_t(qeng_st_.dits_,
                                                         make_labels()));
        };

        switch (runtime_step.runtime_type_) {
            case Type::WHILE:
            case Type::IF:
                // jump immediately after ELSE/END on false
                if (!evaluate_predicate()) {
                    it.jump_to(ctx.else_expr ? *ctx.else_expr
                                             : ctx.end_expr.value());
                }
                break;
            case Type::ELSE:
                it.jump_to(ctx.end_expr.value());
                break;
            case Type::ENDWHILE:
                // jump back on true
                if (evaluate_predicate()) {
                    it.jump_to(ctx.start_expr.value().first);
                }
                break;
            case Type::SET_DITS_RUNTIME:
                if (ctx.set_dits_func) {
                    // evaluate the statement
                    (*ctx.set_dits_func)(internal::proxy_to_engine_dits_t(
                        qeng_st_.dits_, make_labels()));
                }
                break;
            case Type::ENDIF:
            case Type::NONE:
                break;
        }
    }

    /**
     * @brief Executes qpp::internal::QCircuitNOPStep
     *
     * @param nop_step Instance of qpp::internal::QCircuitNOPStep
     */
    virtual void visit_nop_step_(
        [[maybe_unused]] const internal::QCircuitNOPStep& nop_step) {}

  public:
    using QBaseEngine<T, QCircuit>::QBaseEngine;
    using QBaseEngine<T, QCircuit>::execute;

    /**
     * @brief Constructs a quantum engine out of a quantum circuit
     * description
     *
     * @note The quantum circuit description must be an lvalue
     * @see qpp::QEngine(QCircuit&&)
     *
     * @note The initial underlying quantum state is set to
     * \f$|0\rangle^{\otimes n}\f$
     *
     * @param qc Quantum circuit description
     */
    explicit QEngineT(const QCircuit& qc)
        : QBaseEngine<T, QCircuit>{qc}, qeng_st_{this->qc_ptr_}, stats_{} {}

    // traits
    /**
     * @brief qpp::IQEngineTraits::traits_get_name() override
     */
    virtual std::string traits_get_name() const override { return "QEngineT"; }

    /**
     * @brief qpp::IQEngineTraits::traits_is_noisy() override
     */
    virtual bool traits_is_noisy() const override { return false; }

    /**
     * @brief qpp::IQEngineTraits::traits_is_pure() override
     */
    virtual bool traits_is_pure() const override {
        return std::is_same_v<T, ket>;
    }
    // end traits

    // getters
    /**
     * @brief Underlying quantum state
     *
     * @return Underlying quantum state
     */
    T get_state() const override { return qeng_st_.qstate_; }

    /**
     * @brief Vector with the values of the underlying classical dits
     * @see qpp::QEngineT::set_dits()
     *
     * @note When interfacing with OpenQASM, the classical dits/registers
     * are evaluated in little-endian order, with  the least significant bit
     * being stored first. For example, [1,0,0] is interpreted as 1 (and not
     * 4).
     *
     * @return Vector of underlying classical dits
     */
    std::vector<idx> get_dits() const { return qeng_st_.dits_; }

    /**
     * @brief Value of the classical dit at position \a i
     * @see qpp::QEngineT::set_dit()
     *
     * @note When interfacing with OpenQASM, the classical dits/registers
     * are evaluated in little-endian order, with  the least significant bit
     * being stored first. For example, [1,0,0] is interpreted as 1 (and not
     * 4).
     *
     * @param i Classical dit index
     * @return Value of the classical dit at position \a i
     */
    idx get_dit(idx i) const {
        static constexpr char func_name[] = "qpp::QEngineT::get_dit()";

        // EXCEPTION CHECKS
        if (static_cast<std::uintmax_t>(i) >= qeng_st_.dits_.size()) {
            throw exception::OutOfRange(func_name, "i");
        }
        // END EXCEPTION CHECKS

        return qeng_st_.dits_[i];
    }

    /**
     * @brief Vector of underlying measurement outcome probabilities
     *
     * @note Those should be interpreted as conditional probabilities based
     * on the temporal order of the measurements, i.e., if we measure qubit
     * 0, then measure qubit 1, and finally qubit 2, the resulting vector of
     * outcome probabilities probs[2] should be interpreted as the
     * conditional probability of qubit 2 having the outcome it had given
     * that qubit 1 and qubit 0 had their given outcomes, respectively. As
     * an example, if we measure the qubit 0 followed by the qubit 1 of a
     * maximally entangled state \f$(|00\rangle + |11\rangle)/\sqrt{2}\f$,
     * then the vector of outcome probabilities will be [0.5, 1].
     *
     * @note The probability vector has the same length as the vector of
     * classical dits. If the measurement result is stored at the index
     * \a c_reg, then the outcome probability is automatically stored at
     * the same index \a c_reg in the probability vector.
     *
     * @return Vector of underlying measurement outcome probabilities
     */
    std::vector<realT> get_probs() const { return qeng_st_.probs_; }

    /**
     * @brief Check whether qudit \a i was already measured (destructively)
     * w.r.t. the current engine state
     *
     * @param i Qudit index
     * @return True if qudit \a i was already measured, false otherwise
     * @throws qpp::exception::OutOfRange Qudit index is out of range
     */
    bool was_measured_d(idx i) const {
        static constexpr char func_name[] = "qpp::QEngineT::was_measured_d()";

        // EXCEPTION CHECKS
        if (static_cast<std::uintmax_t>(i) >= qeng_st_.subsys_.size()) {
            throw exception::OutOfRange(func_name, "i");
        }
        // END EXCEPTION CHECKS

        return qeng_st_.subsys_[i] == std::numeric_limits<idx>::max();
    }

    /**
     * @brief Vector of already measured (destructively) qudit indexes at
     * the current engine state
     *
     * @return Vector of already measured qudit (destructively) indexes at
     * the current engine state
     */
    std::vector<idx> get_measured_d() const {
        std::vector<idx> result;
        for (idx i = 0; i < this->qc_ptr_->get_nq(); ++i) {
            if (was_measured_d(i)) {
                result.emplace_back(i);
            }
        }

        return result;
    }

    /**
     * @brief Vector of non-measured (destructively) qudit indexes
     *
     * @return Vector of non-measured (destructively) qudit indexes
     */
    std::vector<idx> get_non_measured_d() const {
        std::vector<idx> result;
        for (idx i = 0; i < this->qc_ptr_->get_nq(); ++i) {
            if (!was_measured_d(i)) {
                result.emplace_back(i);
            }
        }

        return result;
    }

    /**
     * @brief Measurement statistics for multiple runs
     *
     * @return Hash table with collected measurement statistics for multiple
     * runs, with hash key being the string representation of the vector of
     * measurement results and value being the number of occurrences (of the
     * vector of measurement results), with the most significant bit located
     * at index 0 (i.e., top/left).
     */
    internal::QEngineStatistics get_stats() const { return stats_; }

    /**
     * @brief Returns true if post-selection was successful (or absent),
     * false otherwise
     */
    bool post_select_ok() const { return qeng_st_.post_select_ok_; }

    /**
     * @brief Returns true if post-selection is enforced (must succeed), false
     * otherwise
     */
    bool get_ensure_post_selection() const {
        return qeng_st_.ensure_post_selection_;
    }

    /**
     * @brief Maximum number of executions of a circuit post-selection step
     * until success
     *
     * @return Maximum number of executions of a post-selection circuit step
     * until success
     */
    idx get_max_post_selection_reps() const {
        return qeng_st_.max_post_selection_reps_;
    }
    // end getters

    // setters
    /**
     * @brief Sets the classical dit at position \a i
     * @see qpp::QEngineT::get_dit()
     *
     * @note When interfacing with OpenQASM, the classical dits/registers
     * are evaluated in little-endian order, with  the least significant bit
     * being stored first. For example, [1,0,0] is interpreted as 1 (and not
     * 4).
     *
     * @param i Classical dit index
     * @param value Classical dit value
     * @return Reference to the current instance
     */
    QEngineT& set_dit(idx i, idx value) {
        static constexpr char func_name[] = "qpp::QEngineT::set_dit()";

        // EXCEPTION CHECKS
        if (static_cast<std::uintmax_t>(i) >= qeng_st_.dits_.size()) {
            throw exception::OutOfRange(func_name, "i");
        }
        // END EXCEPTION CHECKS
        qeng_st_.dits_[i] = value;

        return *this;
    }

    /**
     * @brief Set the classical dits to \a dits
     * @see qpp::QEngineT::get_dits()
     *
     * @note When interfacing with OpenQASM, the classical dits/registers
     * are evaluated in little-endian order, with  the least significant bit
     * being stored first. For example, [1,0,0] is interpreted as 1 (and not
     * 4).
     *
     * @param dits Vector of classical dits, must have the same size as the
     * internal vector of classical dits returned by
     * qpp::QEngineT::get_dits()
     * @return Reference to the current instance
     */
    QEngineT& set_dits(std::vector<idx> dits) {
        static constexpr char func_name[] = "qpp::QEngineT::set_dits()";

        // EXCEPTION CHECKS
        if (dits.size() != qeng_st_.dits_.size()) {
            throw exception::SizeMismatch(func_name, "dits");
        }
        // END EXCEPTION CHECKS
        qeng_st_.dits_ = std::move(dits);

        return *this;
    }

    /**
     * @brief Enforces post-selection (must succeed) when \a val is true
     *
     * @param val If true, repeatedly executes post-selection steps until the
     * post-selection result(s) agree, or until the maximum number of
     * post-selection repetitions is reached, see
     * qpp::QEngineT::set_max_post_selection_reps(), in which case the
     * post-selection is not guaranteed to succeed; check the state of the
     * engine, see qpp::QEngineT::post_select_ok().
     * @return Reference to the current instance
     */
    QEngineT& set_ensure_post_selection(bool val) {
        qeng_st_.ensure_post_selection_ = val;
        return *this;
    }

    /**
     * @brief Sets the underlying quantum state to \a state
     *
     * @note The order is lexicographical with respect to the remaining
     * non-measured qudits
     *
     * @param state State vector
     * @return Reference to the current instance
     */
    QEngineT& set_state(const T& state) override {
        static constexpr char func_name[] = "qpp::QEngineT::set_state()";

        // EXCEPTION CHECKS
        const idx n = static_cast<idx>(get_non_measured_d().size());
        const idx D = internal::ipow_rounded(this->qc_ptr_->get_d(), n);
        if constexpr (std::is_same_v<T, cmat>) {
            if (!internal::check_square_mat(state)) {
                throw exception::MatrixNotSquare(func_name);
            }
        }
        if (static_cast<idx>(state.rows()) != D) {
            throw exception::DimsNotEqual(func_name, "state");
        }
        // END EXCEPTION CHECKS

        qeng_st_.qstate_ = state;

        return *this;
    }

    /**
     * @brief Sets the maximum number of executions of a circuit
     * post-selection step until success
     *
     * @param max_post_selection_reps Maximum number of executions of a
     * post-selection step until success
     * @return Reference to the current instance
     */
    QEngineT& set_max_post_selection_reps(idx max_post_selection_reps) {
        qeng_st_.max_post_selection_reps_ = max_post_selection_reps;
        return *this;
    }
    // end setters

    /**
     * @brief Resets the collected measurement statistics hash table
     *
     * @return Reference to the current instance
     */
    QEngineT& reset_stats() {
        stats_ = {};

        return *this;
    }

    /**
     * @brief Resets the engine
     *
     * Resets the engine's internal state. If \a qstate is provided, it becomes
     * the new initial quantum state; otherwise the engine is initialized to
     * \f$|0\rangle^{\otimes n}\f$.
     *
     * @param qstate Optional initial quantum state for the engine
     * @param reset_stats If true, clears the collected measurement statistics
     */
    virtual QEngineT& reset(std::optional<T> qstate = std::nullopt,
                            bool reset_stats = true) {
        qeng_st_.reset(std::move(qstate));

        if (reset_stats) {
            this->reset_stats();
        }

        return *this;
    }

    /**
     * @brief Executes one step in the quantum circuit description
     *
     * @note Override only this member function in every derived class to
     * achieve the desired behaviour
     *
     * @param it Iterator pointing to the step to be executed
     * @return Reference to the current instance
     */
    QEngineT& execute(QCircuitTraits<QCircuit>::iterator_type& it) override {
        static constexpr char func_name[] = "qpp::QEngineT::execute()";

        // EXCEPTION CHECKS
        // iterator must point to the same quantum circuit description
        const auto elem = *it;
        if (elem.get_qc_ptr() != this->qc_ptr_) {
            throw exception::InvalidIterator(
                func_name,
                "Iterator does not point to the same circuit description");
        }
        if (!this->qc_ptr_->validate_conditionals()) {
            throw exception::InvalidConditional(
                func_name, "Missing QCircuit::cond_end() delimiter");
        }
        // the rest of exceptions are caught by the iterator::operator*()
        // END EXCEPTION CHECKS

        std::visit(
            overloaded{
                [&](const internal::QCircuitRuntimeStep& step) {
                    this->visit_runtime_step_(step, it);
                },
                [&](const internal::QCircuitGateStep& step) {
                    this->visit_gate_step_(step);
                },
                [&](const internal::QCircuitMeasurementStep& step) {
                    this->visit_measurement_step_(step);
                },
                [&](const internal::QCircuitNOPStep& step) {
                    this->visit_nop_step_(step);
                },
            },
            elem.get_step());

        return *this;
    }

    /**
     * @brief Executes one step in the quantum circuit description
     *
     * @note Override only this member function in every derived class to
     * achieve the desired behaviour
     *
     * @param elem Step to be executed
     * @return Reference to the current instance
     */
    QEngineT& execute(
        const typename QCircuitTraits<QCircuit>::value_type& elem) override {
        QCircuitTraits<QCircuit>::iterator_type it(elem.get_qc_ptr(),
                                                   elem.get_ip());
        return this->execute(it);
    }

    /**
     * @brief Executes the entire quantum circuit description
     *
     * @param reps Number of repetitions
     * @return Reference to the current instance
     */
    QEngineT& execute(idx reps = 1) override {
        static constexpr char func_name[] = "qpp::QEngineT::execute()";

        // EXCEPTION CHECKS
        if (reps < 1) {
            throw exception::OutOfRange(func_name, "reps");
        }
        if (!this->qc_ptr_->validate_conditionals()) {
            throw exception::InvalidConditional(
                func_name, "Missing QCircuit::cond_end() delimiter");
        }
        // END EXCEPTION CHECKS

        auto steps_as_iterators =
            reps > 1 ? internal::canonical_form(*this->qc_ptr_)
                     : internal::circuit_as_iterators(*this->qc_ptr_);

        // nothing to execute for an empty circuit
        if (steps_as_iterators.empty()) {
            return *this;
        }

        // save the initial engine's post-selection settings
        const bool ensure_post_selection = qeng_st_.ensure_post_selection_;
        const idx max_post_selection_reps = qeng_st_.max_post_selection_reps_;

        this->reset(qeng_st_.qstate_, false); // keep the statistics
        this->set_ensure_post_selection(ensure_post_selection);
        this->set_max_post_selection_reps(max_post_selection_reps);

        auto [can_sample, optimize_up_to_pos] =
            can_sample_from_(steps_as_iterators);
        qeng_st_.can_sample_ = reps > 1 && can_sample;

        // execute everything ONCE in the interval [0, optimize_up_to_pos)
        // this prefix contains no runtime steps, so execute sequentially
        for (idx i = 0; i < optimize_up_to_pos; ++i) {
            execute(steps_as_iterators[i]);
        }

        // execute repeatedly everything in the remaining interval
        // can sample: every step from now on is a projective measurement
        if (qeng_st_.can_sample_) {
            execute_measurement_steps_with_sampling_and_postselection_retries_(
                steps_as_iterators, optimize_up_to_pos, reps);
        }
        // cannot sample
        else {
            execute_steps_with_postselection_retries_(steps_as_iterators,
                                                      optimize_up_to_pos, reps);
        }

        return *this;
    }

    /**
     * @brief qpp::IJSON::to_JSON() override
     *
     * Displays the state of the engine in JSON format
     *
     * @param enclosed_in_curly_brackets If true, encloses the result in
     * curly brackets
     * @return String containing the JSON representation of the state of the
     * engine
     */
    std::string to_JSON(bool enclosed_in_curly_brackets = true) const override {
        std::ostringstream ss;
        const auto opts = IOManipContainerOpts{}.set_sep(", ");

        if (enclosed_in_curly_brackets) {
            ss << '{';
        }

        ss << QBaseEngine<T, QCircuit>::to_JSON(false)
           << ", \"sampling\": " << (qeng_st_.can_sample_ ? "true" : "false")
           << ", \"measured/discarded (destructively)\": "
           << disp(get_measured_d(), opts)
           << ", \"non-measured (destructively)/non-discarded\": "
           << disp(get_non_measured_d(), opts)
           << ", \"last probs\": " << disp(qeng_st_.probs_, opts)
           << ", \"last dits\": " << disp(qeng_st_.dits_, opts);

        // compute the statistics
        if (!stats_.data().empty()) {
            ss << ", \"stats\": " << stats_.to_JSON();
        }

        if (enclosed_in_curly_brackets) {
            ss << '}';
        }

        return ss.str();
    }

  private:
    /**
     * @brief qpp::IDisplay::display() override
     *
     * Writes to the output stream a textual representation of the state of
     * the engine
     *
     * @param os Output stream passed by reference
     * @return Reference to the output stream
     */
    std::ostream& display(std::ostream& os) const override {
        os << '[' << traits_get_name() << ']';
        if (qeng_st_.can_sample_) {
            os << " (Sampling)";
        }
        os << '\n';

        os << "<QCircuit nq: " << this->get_circuit().get_nq()
           << ", nc: " << this->get_circuit().get_nc()
           << ", d: " << this->get_circuit().get_d();

        if (const auto name = this->get_circuit().get_name()) {
            os << ", name: \"" << *name << '\"';
        }
        os << ">\n";

        const auto opts = IOManipContainerOpts{}.set_sep(", ");
        os << "last probs: " << disp(qeng_st_.probs_, opts) << '\n';
        os << "last dits: " << disp(qeng_st_.dits_, opts);

        // compute the statistics
        if (!stats_.data().empty()) {
            os << '\n' << stats_;
        }

        return os;
    }
}; /* class QEngineT */

/**
 * @class qpp::QEngine
 * @brief Pure state quantum engine
 * @see qpp::QEngineT
 *
 * @note Kept for backwards compatibility, use qpp::QKetEngine
 */
struct QEngine : public QEngineT<ket> {
    using QEngineT<ket>::QEngineT;
    // traits
    /**
     * @brief qpp::IQEngineTraits::traits_get_name() override
     */
    std::string traits_get_name() const override { return "QEngine"; }
    // end traits
};

/**
 * @class qpp::QKetEngine
 * @brief Pure state quantum engine
 * @see qpp::QEngineT
 */
struct QKetEngine : public QEngineT<ket> {
    using QEngineT<ket>::QEngineT;
    // traits
    /**
     * @brief qpp::IQEngineTraits::traits_get_name() override
     */
    std::string traits_get_name() const override { return "QKetEngine"; }
    // end traits
};

/**
 * @class qpp::QDensityEngine
 * @brief Mixed state quantum engine
 * @see qpp::QEngineT
 */
struct QDensityEngine : public QEngineT<cmat> {
    using QEngineT<cmat>::QEngineT;
    // traits
    /**
     * @brief qpp::IQEngineTraits::traits_get_name() override
     */
    std::string traits_get_name() const override { return "QDensityEngine"; }
    // end traits
};

} /* namespace qpp */

#endif /* QPP_CLASSES_QENGINE_HPP_ */
