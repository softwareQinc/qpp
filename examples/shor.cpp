// Source: ./examples/shor.cpp
//
// Implementation of Shor's quantum algorithm for integer factorization.
// Shor's algorithm finds the prime factors of an integer N by reducing the
// factorization problem to the problem of order-finding (finding the period
// 'r' of a function f(x) = a^x mod N).

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include <qpp/qpp.hpp>

// performs continued fraction expansion to recover a candidate period 'r' from
// the measured phase value x = j/D
std::optional<qpp::bigint> get_candidate_period(qpp::realT x,
                                                qpp::realT threshold) {
    using namespace qpp;
    for (auto [numerator, denominator] : convergents(x, 10)) {
        // skip trivial results where the denominator is 1 or less
        if (denominator <= 1) {
            continue;
        }
        realT approximation =
            static_cast<realT>(numerator) / static_cast<realT>(denominator);

        // check if the convergent is within the allowed heuristic threshold
        if (std::abs(x - approximation) < threshold) {
            return denominator;
        }
    }

    return std::nullopt;
}

// structure to hold data returned from a quantum register measurement
struct MeasurementResult {
    std::vector<qpp::idx> bit_string; // raw measurement outcome (qubit states)
    qpp::idx integer_value; // base-10 integer represented by the bit string
    qpp::realT probability; // probability of observing this specific outcome
    qpp::bigint period_candidate; // period 'r' derived from the measurement
};

// performs a quantum measurement on the first register and attempts to
// extract a candidate period using continued fractions
std::optional<MeasurementResult>
perform_measurement(const qpp::ket& psi, const std::vector<qpp::idx>& subsys,
                    qpp::idx n_count, qpp::idx D_count, qpp::realT threshold) {
    using namespace qpp;
    // perform measurement on the specified qubits
    auto measurement_data = measure_seq(psi, subsys);
    std::vector<idx> bit_string = std::get<measure_idx::res>(measurement_data);
    idx integer_value = multiidx2n(bit_string, std::vector<idx>(n_count, 2));
    realT probability = prod(std::get<measure_idx::prob>(measurement_data));

    // calculate the phase x = j / 2^n_count
    realT x = static_cast<realT>(integer_value) / static_cast<realT>(D_count);

    // attempt to recover the period 'r'
    if (auto r = get_candidate_period(x, threshold)) {
        return MeasurementResult{
            bit_string,
            integer_value,
            probability,
            r.value(),
        };
    }

    return std::nullopt;
}

// classical post-processing: attempts to extract non-trivial factors of N
// using the candidate period 'r'
std::optional<std::pair<qpp::bigint, qpp::bigint>>
find_factors(qpp::bigint a, qpp::bigint N, qpp::bigint r) {
    using namespace qpp;
    // the candidate period must be positive and even
    if (r <= 0 || r % 2 != 0) {
        return std::nullopt;
    }

    // check if a^(r/2) + 1 is a multiple of N (which yields a trivial factor)
    bigint val = modpow(a, static_cast<bigint>(r / 2), N);
    if (val == static_cast<bigint>(N - 1)) {
        return std::nullopt;
    }

    // use GCD to find candidate factors
    bigint p = gcd(val - 1, N);
    bigint q = gcd(val + 1, N);

    // ensure p and q are properly resolved if one resulted in a trivial GCD
    if (p == 1) {
        p = N / q;
    }
    if (q == 1) {
        q = N / p;
    }

    // verify the factors are non-trivial (1 < factor < N)
    if (p > 1 && p < N && q > 1 && q < N) {
        return std::make_pair(p, q);
    }

    return std::nullopt;
}

int main() {
    using namespace qpp;
    bigint N = 21;                   // the number to factor
    auto a = rand<bigint>(3, N - 1); // select a random 'a' co-prime with N
    while (gcd(a, N) != 1) {
        a = rand<bigint>(3, N - 1);
    }

    // counting register: choose 2^n_count >= N^2 for phase estimation
    const idx n_count = static_cast<idx>(
        std::ceil(realT{2} * std::log2(static_cast<realT>(N))));
    // work register: enough qubits to represent residues 0, ..., N - 1
    const idx n_work =
        static_cast<idx>(std::ceil(std::log2(static_cast<realT>(N))));
    const idx n_total = static_cast<idx>(n_count + n_work);

    // State dimensions must fit idx. Check before shifting or allocating.
    if (n_total >= std::numeric_limits<idx>::digits) {
        std::cerr
            << ">> State dimension does not fit the configured idx type.\n";
        return EXIT_FAILURE;
    }
    // The largest exponent used below is 2^(n_count - 1).
    if (n_count > std::numeric_limits<bigint>::digits) {
        std::cerr
            << ">> Modular exponent does not fit the configured bigint type.\n";
        return EXIT_FAILURE;
    }

    const idx D_count = static_cast<idx>(idx{1} << n_count);
    const idx D_total = static_cast<idx>(idx{1} << n_total);

    // heuristic threshold for continued fraction convergence
    // std::pow is used instead of bit shifting to preserve fractional powers
    // when the exponent calculation results in a non-integer value
    const realT threshold =
        realT{1} /
        std::pow(realT{2}, (static_cast<realT>(n_count) - realT{1}) / realT{2});

    std::cout << ">> Factoring N = " << N << " with coprime a = " << a << '\n';
    std::cout << ">> Counting qubits: " << n_count
              << ", work qubits: " << n_work << ", total qubits: " << n_total
              << '\n';
    std::cout << ">> Counting dimension: " << D_count
              << ", state dimension: " << D_total << '\n';

    // map qubits to the first and second registers
    std::vector<idx> first_subsys(n_count), second_subsys(n_work);
    std::iota(first_subsys.begin(), first_subsys.end(), 0);
    std::iota(second_subsys.begin(), second_subsys.end(), n_count);

    // QUANTUM STAGE
    // initialize: counting register |0...0>, work register |0...01>
    ket psi = kron(st.zero(static_cast<idx>(n_total - 1)), 1_ket);

    // apply Hadamards to the first register to create a uniform superposition
    for (idx i = 0; i < n_count; ++i) {
        psi = apply(psi, gt.H, {i});
    }

    // modular exponentiation: perform controlled-U^j operations
    for (idx i = 0; i < n_count; ++i) {
        bigint j = static_cast<bigint>(bigint{1} << (n_count - i - 1));
        bigint aj = modpow(a, j, N);

        // apply controlled modular multiplication (U^j)
        // NOTE: in a production circuit, this would be decomposed into base
        // gates.
        psi = applyCTRL(
            psi, gt.MODMUL(static_cast<idx>(aj), static_cast<idx>(N), n_work),
            {i}, second_subsys);
    }

    // apply Inverse Quantum Fourier Transform to the first register
    psi = applyTFQ(psi, first_subsys);

    // MEASUREMENT STAGE 1
    // measure the first register and attempt to derive the period 'r'
    auto m1 =
        perform_measurement(psi, first_subsys, n_count, D_count, threshold);
    if (!m1) {
        std::cout << ">> Factoring failed at stage 1, please try again!\n";
        std::exit(EXIT_FAILURE);
    }
    std::cout << ">> First measurement:  "
              << disp(m1->bit_string, IOManipContainerOpts{}.set_sep(" "))
              << " (j = " << m1->integer_value << ") with probability "
              << m1->probability << '\n';

    // MEASUREMENT STAGE 2
    // repeat measurement to acquire a second candidate period
    auto m2 =
        perform_measurement(psi, first_subsys, n_count, D_count, threshold);
    if (!m2) {
        std::cout << ">> Factoring failed at stage 2, please try again!\n";
        std::exit(EXIT_FAILURE);
    }
    std::cout << ">> Second measurement: "
              << disp(m2->bit_string, IOManipContainerOpts{}.set_sep(" "))
              << " (j = " << m2->integer_value << ") with probability "
              << m2->probability << '\n';

    // POST-PROCESSING STAGE 3
    // combine periods using Least Common Multiple (LCM) to improve success
    // probability
    bigint r1 = m1->period_candidate;
    bigint r2 = m2->period_candidate;
    bigint r = lcm(r1, r2);

    std::cout << ">> r = " << r << ", a^r mod N = " << modpow(a, r, N) << '\n';

    // use the period to identify the factors
    if (auto factors = find_factors(a, N, r)) {
        auto [p, q] = factors.value();
        std::cout << ">> Factors: " << p << " " << q << '\n';
    } else {
        std::cout << ">> Factoring failed at stage 3, please try again!\n";
        std::exit(EXIT_FAILURE);
    }
}
