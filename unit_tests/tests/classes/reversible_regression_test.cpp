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

#include <limits>
#include <string>
#include <utility>

#include "gtest/gtest.h"

#include "qpp/classes/reversible.hpp"

using namespace qpp;

TEST(qpp_DynamicBitset, PaddingBits) {
    constexpr idx W = std::numeric_limits<DynamicBitset::value_type>::digits;

    for (idx n : {idx{0}, idx{1}, idx{W - 1}, W, idx{W + 1}, idx{2 * W},
                  idx{2 * W + 1}}) {
        SCOPED_TRACE(n);
        DynamicBitset bits(n);
        DynamicBitset ones(n);
        for (idx i = 0; i < n; ++i) {
            ones.set(i);
        }

        EXPECT_EQ(n == 0, bits.all());
        EXPECT_TRUE(bits.none());
        EXPECT_EQ(0, bits.count());
        EXPECT_TRUE(ones.all());
        EXPECT_EQ(n, ones.count());

        bits.set();
        EXPECT_EQ(ones, bits);
        EXPECT_TRUE(bits.all());
        EXPECT_EQ(n, bits.count());

        bits.flip();
        EXPECT_TRUE(bits.none());
        EXPECT_FALSE(bits.any());
        EXPECT_EQ(0, bits.count());
        EXPECT_EQ(DynamicBitset(n), bits);
        EXPECT_EQ(n, ones - bits);

        bits.flip();
        EXPECT_EQ(ones, bits);

        const auto padding_mask =
            ~((DynamicBitset::value_type{1} << (n % W)) - 1);
        EXPECT_EQ(0, bits.data().back() & padding_mask);
    }
}

TEST(qpp_BitCircuit, FredkinGateStatistics) {
    for (const std::string initial : {"000", "001", "010", "011", "100",
                                      "101", "110", "111"}) {
        SCOPED_TRACE(initial);
        BitCircuit circuit(initial);
        std::string expected = initial;
        if (expected[0] == '1') {
            std::swap(expected[1], expected[2]);
        }

        circuit.FRED(0, 1, 2);
        EXPECT_EQ(expected, circuit.to_string());
        EXPECT_EQ(1, circuit.get_gate_count());
        EXPECT_EQ(1, circuit.get_gate_count("FRED"));
        EXPECT_EQ(0, circuit.get_gate_count("SWAP"));
        EXPECT_EQ(0, circuit.get_gate_count("NOT"));
        EXPECT_EQ(1, circuit.get_gate_depth());
        EXPECT_EQ(1, circuit.get_gate_depth("FRED"));
    }
}

TEST(qpp_BitCircuit, SwapGateStatistics) {
    for (const std::string initial : {"00", "01", "10", "11"}) {
        SCOPED_TRACE(initial);
        BitCircuit circuit(initial);
        std::string expected = initial;
        std::swap(expected[0], expected[1]);

        circuit.SWAP(0, 1);
        EXPECT_EQ(expected, circuit.to_string());
        EXPECT_EQ(1, circuit.get_gate_count());
        EXPECT_EQ(1, circuit.get_gate_count("SWAP"));
        EXPECT_EQ(0, circuit.get_gate_count("NOT"));
        EXPECT_EQ(0, circuit.get_gate_count("X"));
        EXPECT_EQ(1, circuit.get_gate_depth());
        EXPECT_EQ(1, circuit.get_gate_depth("SWAP"));
    }
}

TEST(qpp_BitCircuit, GateDepthAndReset) {
    BitCircuit circuit("101010");
    circuit.X(0).NOT(1).CNOT(2, 3).SWAP(4, 5);

    EXPECT_EQ(4, circuit.get_gate_count());
    EXPECT_EQ(1, circuit.get_gate_depth());
    EXPECT_EQ(2, circuit.get_gate_count("NOT"));
    EXPECT_EQ(2, circuit.get_gate_count("X"));
    EXPECT_EQ(1, circuit.get_gate_depth("NOT"));

    circuit.FRED(0, 2, 4).TOF(1, 3, 5);
    EXPECT_EQ(6, circuit.get_gate_count());
    EXPECT_EQ(2, circuit.get_gate_depth());

    circuit.NOT(0);
    EXPECT_EQ(7, circuit.get_gate_count());
    EXPECT_EQ(3, circuit.get_gate_depth());
    EXPECT_EQ(2, circuit.get_gate_depth("X"));

    EXPECT_EQ(0, circuit.get_gate_count("unknown"));
    EXPECT_EQ(0, circuit.get_gate_depth("unknown"));

    circuit.reset();
    EXPECT_TRUE(circuit.none());
    EXPECT_EQ(0, circuit.get_gate_count());
    EXPECT_EQ(0, circuit.get_gate_depth());
    for (const std::string name : {"X", "NOT", "CNOT", "SWAP", "TOF", "FRED"}) {
        EXPECT_EQ(0, circuit.get_gate_count(name));
        EXPECT_EQ(0, circuit.get_gate_depth(name));
    }

    circuit.NOT(0).SWAP(1, 2);
    EXPECT_EQ(2, circuit.get_gate_count());
    EXPECT_EQ(1, circuit.get_gate_depth());
}
