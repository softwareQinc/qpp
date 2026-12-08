import argparse
import time

import numpy as np

import pyqpp as qpp


def main() -> None:
    parser = argparse.ArgumentParser(description="Quantum Fourier transform")
    parser.add_argument("nq", type=int, help="Number of qubits")
    parser.add_argument(
        "--no-swaps", action="store_true", help="Skip the final SWAP gates"
    )
    parser.add_argument(
        "--density", action="store_true", help="Simulate using density matrices"
    )
    parser.add_argument(
        "--checks", action="store_true", help="Enable correctness checks"
    )
    args = parser.parse_args()

    perform_swaps: bool = not args.no_swaps
    kets = not args.density
    checks = args.checks

    n = args.nq
    D = 2**n
    qubits = [1] * n

    fun = qpp.mket if kets else qpp.mprj

    state = np.array(fun(qubits), dtype=np.complex128, order="F")
    state_0 = state.copy(order="F")

    Rj = np.empty(2, dtype=np.complex128)

    t = time.perf_counter()

    for i in range(n):
        qpp.apply_inplace(state, qpp.gates.H, [i])

        for j in range(2, n - i + 1):
            Rj[0] = 1
            Rj[1] = qpp.omega(2**j)

            qpp.applyCTRL_diag_inplace(state, Rj, [i + j - 1], [i])

    if perform_swaps:
        for i in range(n // 2):
            qpp.apply_inplace(state, qpp.gates.SWAP, [i, n - i - 1])

    print(f"\n>> Took: {time.perf_counter() - t} seconds")

    if checks and perform_swaps and n < 14:
        F = qpp.gates.Fd(D)

        if kets:
            norm_diff = np.linalg.norm(state - F @ state_0)
        else:
            norm_diff = np.linalg.norm(state - F @ state_0 @ F.conj().T)

        print(f">> Norm difference: {norm_diff}")


if __name__ == "__main__":
    main()
