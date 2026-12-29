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
 * @file qpp/classes/reversible.hpp
 * @brief Support for classical reversible circuits
 */

#ifndef QPP_CLASSES_REVERSIBLE_HPP_
#define QPP_CLASSES_REVERSIBLE_HPP_

#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <optional>
#include <ostream>
#include <random>
#include <string>
#include <string_view>
#include <vector>

#include "qpp/types.hpp"

#include "qpp/classes/idisplay.hpp"
#include "qpp/classes/ijson.hpp"

namespace qpp {
/**
 * @class qpp::DynamicBitset
 * @brief Dynamic bitset class, allows the specification of the number of bits
 * at runtime
 *
 * @note qpp::DynamicBitset assumes that the first bit (location 0 in the
 * bitset) is on the right (least significant bit), and the last bit (location
 * n-1 in the bitset) is on the left (most significant bit); that is, assumes
 * little-endian order
 * @note qpp::DynamicBitset does not perform any exception checking (only
 * asserts in Debug mode). This is due to performance considerations
 * @note The interface mimics std::bitset<>
 */
class DynamicBitset : public IDisplay {
  public:
    using value_type = unsigned int; ///< type of the storage elements
    using storage_type = std::vector<value_type>; ///< type of the storage

  protected:
    static constexpr idx word_bits_ = std::numeric_limits<value_type>::digits;

    idx storage_size_; ///< storage size
    idx n_;            ///< number of bits
    storage_type v_;   ///< storage space

    /**
     * @brief Index of the \a pos bit in the storage space
     *
     * @param pos Bit location
     * @return Index of the \a pos bit in the storage space
     */
    static idx index_(idx pos) noexcept { return pos / word_bits_; }

    /**
     * @brief Offset of the \a pos bit in the storage space relative to its
     * index
     *
     * @param pos Bit location
     * @return Offset of the \a pos bit in the storage space relative to its
     * index
     */
    static idx offset_(idx pos) noexcept { return pos % word_bits_; }

    // Mask of a single bit in its storage word
    static value_type bit_mask_(idx pos) noexcept {
        return value_type{1} << offset_(pos);
    }

    // The last word contains only size() % word_bits_ logical bits
    // Preserve the existing extra storage word for word-aligned sizes
    value_type last_word_mask_() const noexcept {
        return (value_type{1} << offset_(n_)) - value_type{1};
    }

    // Keep unused storage bits zero after bulk operations
    void clear_padding_() noexcept { v_.back() &= last_word_mask_(); }

    static idx popcount_(value_type word) noexcept {
        return static_cast<idx>(std::bitset<word_bits_>{word}.count());
    }

  public:
    /**
     * @brief Constructor, initializes all bits to false (zero)
     *
     * @param n Number of bits in the bitset
     */
    explicit DynamicBitset(idx n)
        : storage_size_{static_cast<idx>(index_(n) + 1)}, n_{n},
          v_(storage_size_) {}

    /**
     * @brief Constructs a dynamic bitset instance out of a string
     *
     * @param str String, \a str[0] corresponds to the left bit (most
     * significant) in the bitset, i.e., corresponds to the bit at position n-1
     * @param zero Character representing false (zero)
     * @param one Character representing true (one)
     */
    explicit DynamicBitset(std::string str, char zero = '0',
                           [[maybe_unused]] char one = '1')
        : DynamicBitset{static_cast<idx>(str.size())} {
        for (idx i = 0; i < size(); ++i) {
            assert(str[i] == zero || str[i] == one);
            set(size() - 1 - i, str[i] != zero);
        }
    }

    /**
     * @brief Default virtual destructor
     */
    ~DynamicBitset() override = default;

    /* getters */

    /**
     * @brief Raw storage space of the bitset
     *
     * @return Const reference to the underlying storage space, whose unused
     * bits are zero
     */
    const storage_type& data() const { return v_; }

    /**
     * @brief Number of bits stored in the bitset
     *
     * @return Number of bits stored in the bitset
     */
    idx size() const noexcept { return n_; }

    /**
     * @brief Size of the underlying storage space (in units of value_type,
     * unsigned int by default)
     *
     * @return Size of the underlying storage space
     */
    idx storage_size() const noexcept { return storage_size_; }

    /**
     * @brief Number of bits set to one in the bitset (Hamming weight)
     *
     * @return Hamming weight
     */
    idx count() const noexcept {
        idx result = 0;
        for (auto word : v_) {
            result += popcount_(word);
        }

        return result;
    }

    /**
     * @brief The value of the bit at position \a pos
     *
     * @param pos Position in the bitset
     * @return Value of the bit at position \a pos
     */
    bool get(idx pos) const noexcept {
        assert(pos < size());

        return (v_[index_(pos)] & bit_mask_(pos)) != 0;
    }

    /**
     * @brief Checks whether none of the bits are set
     *
     * @return True if none of the bits are set
     */
    bool none() const noexcept {
        return std::none_of(v_.begin(), v_.end(),
                            [](value_type word) { return word != 0; });
    }

    /**
     * @brief Checks whether all bits are set
     *
     * @return True if all of the bits are set
     */
    bool all() const noexcept {
        return std::all_of(v_.begin(), v_.end() - 1,
                           [](value_type word) {
                               return word ==
                                      std::numeric_limits<value_type>::max();
                           }) &&
               v_.back() == last_word_mask_();
    }

    /**
     * @brief Checks whether any bit is set
     *
     * @return True if any of the bits is set
     */
    bool any() const noexcept { return !none(); }

    /* setters */
    /**
     * @brief Sets the bit at position \a pos
     *
     * @param pos Position in the bitset
     * @param value Bit value
     * @return Reference to the current instance
     */
    DynamicBitset& set(idx pos, bool value = true) {
        assert(pos < size());

        auto& word = v_[index_(pos)];
        const auto mask = bit_mask_(pos);
        if (value) {
            word |= mask;
        } else {
            word &= ~mask;
        }

        return *this;
    }

    /**
     * @brief Set all bits to true
     *
     * @return Reference to the current instance
     */
    DynamicBitset& set() noexcept {
        std::fill(v_.begin(), v_.end(), std::numeric_limits<value_type>::max());
        clear_padding_();

        return *this;
    }

    /**
     * @brief Sets the bit at position \a pos according to a Bernoulli(p)
     * distribution
     *
     * @param pos Position in the bitset
     * @param p Probability
     * @return Reference to the current instance
     */
    DynamicBitset& rand(idx pos, realT p = realT{0.5}) {
        assert(pos < size());

        std::mt19937 gen{std::random_device{}()};
        std::bernoulli_distribution d(p);

        set(pos, d(gen));

        return *this;
    }

    /**
     * @brief Sets all bits according to a Bernoulli(p) distribution
     *
     * @param p Probability
     * @return Reference to the current instance
     */
    DynamicBitset& rand(realT p = realT{0.5}) {
        std::mt19937 gen{std::random_device{}()};
        std::bernoulli_distribution d(p);

        for (idx i = 0; i < size(); ++i) {
            set(i, d(gen));
        }

        return *this;
    }

    /**
     * @brief Sets the bit at position \a pos to false
     *
     * @param pos Position in the bitset
     * @return Reference to the current instance
     */
    DynamicBitset& reset(idx pos) { return set(pos, false); }

    /**
     * @brief Set all bits to false
     *
     * @return Reference to the current instance
     */
    virtual DynamicBitset& reset() noexcept {
        std::fill(v_.begin(), v_.end(), value_type{0});

        return *this;
    }

    /**
     * @brief Flips the bit at position \a pos
     *
     * @param pos Position in the bitset
     * @return Reference to the current instance
     */
    DynamicBitset& flip(idx pos) {
        assert(pos < size());

        v_[index_(pos)] ^= bit_mask_(pos);

        return *this;
    }

    /**
     * @brief Flips all bits
     *
     * @return Reference to the current instance
     */
    DynamicBitset& flip() noexcept {
        for (auto& word : v_) {
            word = ~word;
        }
        clear_padding_();

        return *this;
    }

    /* operators */
    /**
     * @brief Equality operator
     *
     * @param rhs DynamicBitset against which the equality is being tested
     * @return True if the bitsets are equal (bit by bit), false otherwise
     */
    bool operator==(const DynamicBitset& rhs) const noexcept {
        assert(size() == rhs.size());

        return size() == rhs.size() && v_ == rhs.v_;
    }

    /**
     * @brief Inequality operator
     *
     * @param rhs DynamicBitset against which the inequality is being tested
     * @return True if the bitsets are not equal (bit by bit), false otherwise
     */
    bool operator!=(const DynamicBitset& rhs) const noexcept {
        return !(*this == rhs);
    }

    /**
     * @brief Number of places the two bitsets differ (Hamming distance)
     *
     * @param rhs DynamicBitset against which the Hamming distance is
     * computed
     * @return Hamming distance
     */
    idx operator-(const DynamicBitset& rhs) const noexcept {
        assert(size() == rhs.size());

        idx result = 0;
        for (idx i = 0; i < storage_size(); ++i) {
            result += popcount_(v_[i] ^ rhs.v_[i]);
        }

        return result;
    }

    /* input/output */
    /**
     * @brief String representation
     *
     * @param zero Character representing false (zero)
     * @param one Character representing true (one)
     * @return Bitset as a string
     */
    virtual std::string to_string(char zero = '0', char one = '1') const {
        std::string result(size(), zero);
        for (idx i = 0; i < size(); ++i) {
            result[size() - 1 - i] = get(i) ? one : zero;
        }

        return result;
    }

  protected:
    /**
     * @brief qpp::IDisplay::display() override
     *
     * Writes to the output stream a textual representation of the bitset
     * (displays the bitset bit by bit), with the first bit (location 0 in the
     * bitset) on the right (least significant bit), and the last bit (location
     * n-1 in the bitset) on the left (most significant bit); that is,
     * little-endian order
     *
     * @param os Output stream passed by reference
     * @return Reference to the output stream
     */
    std::ostream& display(std::ostream& os) const override {
        return os << this->to_string();
    }
}; /* class DynamicBitset */

/**
 * @class qpp::BitCircuit
 * @brief Classical reversible circuit simulator
 *
 * @note Computations are done on-the-fly, that is, gates are not stored, but
 * applied at once on the internal bit state of the circuit. This allows
 * simulation of very large circuits (with billions of bits and gates)
 *
 * @note qpp::BitCircuit assumes that the first bit (bit at position 0) is on
 * the left (most significant bit), and the last bit (bit at position n-1) is on
 * the right (least significant bit); that is, assumes big-endian order
 * @note Each gate invocation is counted once, regardless of the input bit
 * values. Depth is computed using greedy, non-overlapping layers in gate order
 * @note qpp::BitCircuit does not perform any exception checking (only asserts
 * in Debug mode). This is due to performance considerations.
 */
class BitCircuit : public DynamicBitset, public IJSON {
    enum class Gate { NOT, CNOT, SWAP, TOF, FRED };

    // Same order as Gate.
    static constexpr std::array<std::string_view, 5> gate_names_{
        "NOT", "CNOT", "SWAP", "TOF", "FRED"};

    // Counts and greedy, non-overlapping gate layers for one gate category
    struct GateStats {
        idx count = 0;
        idx depth = 0;
        DynamicBitset occupied;

        explicit GateStats(idx n) : occupied{n} {}

        void record(std::initializer_list<idx> bits) {
            if (count++ == 0) {
                depth = 1;
            } else if (std::any_of(bits.begin(), bits.end(),
                                   [this](idx i) { return occupied.get(i); })) {
                occupied.reset();
                ++depth;
            }

            for (idx i : bits) {
                occupied.set(i);
            }
        }

        void reset() noexcept {
            count = depth = 0;
            occupied.reset();
        }
    };

    std::array<GateStats, gate_names_.size()> gate_stats_{
        GateStats{size()}, GateStats{size()}, GateStats{size()},
        GateStats{size()}, GateStats{size()}};
    GateStats total_stats_{size()};

    void record_gate_(Gate gate, std::initializer_list<idx> bits) {
        gate_stats_[static_cast<std::size_t>(gate)].record(bits);
        total_stats_.record(bits);
    }

    const GateStats*
    get_gate_stats_(const std::optional<std::string>& name) const noexcept {
        // Retain the old internal total key for backward compatibility
        if (!name || *name == __FILE__ "__total__") {
            return &total_stats_;
        }

        std::string_view key = *name;
        if (key == "X") {
            key = "NOT";
        }

        const auto it = std::find(gate_names_.begin(), gate_names_.end(), key);
        return it == gate_names_.end() ? nullptr
                                       : &gate_stats_[it - gate_names_.begin()];
    }

    // Swap state bits without recording additional gates
    void swap_bits_(idx i, idx j) {
        if (get(i) != get(j)) {
            flip(i).flip(j);
        }
    }

  public:
    /**
     * @brief Constructs a bit circuit instance
     *
     * @param n Number of classical bits
     */
    explicit BitCircuit(idx n) : DynamicBitset{n} {}

    /**
     * @brief Constructs a bit circuit instance out of a string
     *
     * @param str String, with \a str[0] corresponding to the top bit 0 (most
     * significant) in the circuit, i.e., the bit at position 0
     * @param zero Character representing false (zero)
     * @param one Character representing true (one)
     */
    explicit BitCircuit(std::string str, char zero = '0',
                        [[maybe_unused]] char one = '1')
        : BitCircuit{static_cast<idx>(str.size())} {
        for (idx i = 0; i < size(); ++i) {
            assert(str[i] == zero || str[i] == one);
            set(i, str[i] != zero);
        }
    }

    /**
     * @brief Explicit conversion constructor, used to initialize a
     * qpp::BitCircuit with a qpp::DynamicBitset
     *
     * @param dynamic_bitset Dynamic bitset
     */
    explicit BitCircuit(const DynamicBitset& dynamic_bitset)
        : DynamicBitset{dynamic_bitset} {}

    /**
     * @brief Not gate (bit flip)
     * @see qpp::BitCircuit::NOT()
     *
     * @param i Bit position in the circuit
     * @return Reference to the current instance
     */
    BitCircuit& X(idx i) { return NOT(i); }

    /**
     * @brief Default virtual destructor
     */
    ~BitCircuit() override = default;

    /**
     * @brief NOT gate (bit flip)
     * @see qpp::BitCircuit::X()
     *
     * @param i Bit position in the circuit
     * @return Reference to the current instance
     */
    BitCircuit& NOT(idx i) {
        flip(i);
        record_gate_(Gate::NOT, {i});

        return *this;
    }

    /**
     * @brief Controlled-NOT gate
     *
     * @param ctrl Control bit index
     * @param target Target bit index
     * @return Reference to the current instance
     */
    BitCircuit& CNOT(idx ctrl, idx target) {
        assert(ctrl < size() && target < size());
        assert(ctrl != target);

        v_[index_(target)] ^= static_cast<value_type>(get(ctrl))
                              << offset_(target);
        record_gate_(Gate::CNOT, {ctrl, target});

        return *this;
    }

    /**
     * @brief Toffoli gate
     *
     * @param i Control first bit index
     * @param j Control second bit index
     * @param k Target bit index
     * @return Reference to the current instance
     */
    BitCircuit& TOF(idx i, idx j, idx k) {
        assert(i < size() && j < size() && k < size());
        assert(i != j && i != k && j != k);

        v_[index_(k)] ^=
            (static_cast<value_type>(get(i)) & static_cast<value_type>(get(j)))
            << offset_(k);
        record_gate_(Gate::TOF, {i, j, k});

        return *this;
    }

    /**
     * @brief Swap gate
     *
     * @param i Bit index
     * @param j Bit index
     * @return Reference to the current instance
     */
    BitCircuit& SWAP(idx i, idx j) {
        assert(i < size() && j < size());
        assert(i != j);

        swap_bits_(i, j);
        record_gate_(Gate::SWAP, {i, j});

        return *this;
    }

    /**
     * @brief Fredkin gate (Controlled-SWAP)
     *
     * @param i Control bit index
     * @param j Target first bit index
     * @param k Target second bit index
     * @return Reference to the current instance
     */
    BitCircuit& FRED(idx i, idx j, idx k) {
        assert(i < size() && j < size() && k < size());
        assert(i != j && i != k && j != k);

        if (get(i)) {
            swap_bits_(j, k);
        }
        record_gate_(Gate::FRED, {i, j, k});

        return *this;
    }

    /**
     * @brief Resets the circuit to all-zero, clears all gates
     *
     * @return Reference to the current instance
     */
    BitCircuit& reset() noexcept override {
        DynamicBitset::reset();
        for (auto& stats : gate_stats_) {
            stats.reset();
        }
        total_stats_.reset();

        return *this;
    }

    // getters
    /**
     * @brief Bit circuit gate count
     *
     * @param name Optional, gate name. Possible names are NOT (X), CNOT, SWAP,
     * TOF, FRED. If absent (default), this function computes the total circuit
     * gate count
     * @return Gate count
     */
    idx get_gate_count(std::optional<std::string> name = std::nullopt) const {
        const auto* stats = get_gate_stats_(name);

        return stats ? stats->count : 0;
    }

    /**
     * @brief Bit circuit gate depth
     *
     * @param name Optional, gate name. Possible names are NOT (X), CNOT, SWAP,
     * TOF, FRED. If absent (default), this function computes the total circuit
     * gate depth
     * @return Gate depth
     */
    idx get_gate_depth(std::optional<std::string> name = std::nullopt) const {
        const auto* stats = get_gate_stats_(name);

        return stats ? stats->depth : 0;
    }
    // end getters

    /**
     * @brief qpp::IJSON::to_JSON() override
     *
     * Displays the bit circuit in JSON format
     *
     * @param enclosed_in_curly_brackets If true, encloses the result in curly
     * brackets
     * @return String containing the JSON representation of the state of the
     * circuit
     */
    std::string to_JSON(bool enclosed_in_curly_brackets = true) const override {
        std::string result;

        if (enclosed_in_curly_brackets) {
            result += "{";
        }

        result += "\"n\" : " + std::to_string(n_);
        result +=
            ", \"total gate count\" : " + std::to_string(get_gate_count());
        result +=
            ", \"total gate depth\" : " + std::to_string(get_gate_depth());
        result += ", \"bit state\" : \"" + this->to_string() + '\"';
        result += ", \"Hamming weight\" : " + std::to_string(count());

        if (enclosed_in_curly_brackets) {
            result += "}";
        }

        return result;
    }

    /* input/output */
    /**
     * @brief String representation
     *
     * @param zero Character representing false (zero)
     * @param one Character representing true (one)
     * @return Bits in the bit circuit as a string
     */
    std::string to_string(char zero = '0', char one = '1') const override {
        std::string result(size(), zero);
        for (idx i = 0; i < size(); ++i) {
            result[i] = get(i) ? one : zero;
        }

        return result;
    }

  private:
    /**
     * @brief qpp::IDisplay::display() override
     *
     * Writes to the output stream a textual representation of the bit circuit,
     * with the first bit (at position 0, or top of the circuit) on the left
     * (most significant bit), and the last bit (at position n-1, or bottom of
     * the circuit) on the right (least significant bit); that is, big-endian
     * order
     *
     * @param os Output stream passed by reference
     * @return Reference to the output stream
     */
    std::ostream& display(std::ostream& os) const override {
        os << "n = " << n_ << '\n';
        os << "total gate count: " << get_gate_count() << '\n';
        os << "total gate depth: " << get_gate_depth() << '\n';
        os << "bit state: " << this->to_string() << '\n';
        os << "Hamming weight: " << count();

        return os;
    }

}; /* class BitCircuit */

} /* namespace qpp */

#endif /* QPP_CLASSES_REVERSIBLE_HPP_ */
