#!/usr/bin/env bash

# Quantum++ numeric type configuration tests
#
# Builds Quantum++ and runs the unit tests for all supported combinations of
# index, big integer, and floating-point types (96 configurations).
#
# Run from the Quantum++ repository root:
#
#   ./unit_tests/test_numeric_types.sh
#   JOBS=8 ./unit_tests/test_numeric_types.sh
#
# Saves the complete build and test output, along with extracted compiler and
# test diagnostics, for every configuration. The script stops at the first
# failing configuration.

set -euo pipefail

# Configuration (single compilation job by default)
BUILD_DIR="${BUILD_DIR:-build_tests_numeric_types}"
LOG_DIR="${LOG_DIR:-logs_tests_numeric_types}"
JOBS="${JOBS:-1}"

# Supported index types (QPP_IDX)
IDX_TYPES=(
    "short"
    "unsigned short"
    "int"
    "unsigned int"
    "long"
    "unsigned long"
    "long long"
    "unsigned long long"
)

# Supported signed integer types (QPP_BIGINT)
BIGINT_TYPES=(
    "short"
    "int"
    "long"
    "long long"
)

# Supported floating-point types (QPP_FP)
FP_TYPES=(
    "float"
    "double"
    "long double"
)

# MATLAB configuration (uncomment to enable)
MATLAB_OPTS=(
    # -DQPP_ENABLE_MATLAB=ON
    # -DMatlab_ROOT_DIR=/Applications/MATLAB_R2026b.app
)

# Create the directory for build and test logs
mkdir -p "$LOG_DIR"

# Initialize configuration counters
total=$((${#IDX_TYPES[@]} * ${#BIGINT_TYPES[@]} * ${#FP_TYPES[@]}))
current=0
passed=0
with_diagnostics=0

# Iterate over the Cartesian product of all supported numeric types
for idx in "${IDX_TYPES[@]}"; do
    for bigint in "${BIGINT_TYPES[@]}"; do
        for fp in "${FP_TYPES[@]}"; do
            current=$((current + 1))

            # Generate a filesystem-friendly configuration name
            config="${idx// /_}-${bigint// /_}-${fp// /_}"

            log="$LOG_DIR/$config.log"
            diagnostics="$LOG_DIR/$config-diagnostics.log"

            echo
            echo "============================================================"
            echo "[$current/$total] IDX=$idx BIGINT=$bigint FP=$fp"
            echo "============================================================"

            # Configure, build, and run the unit tests, capturing both
            # standard output and standard error in the configuration log.
            # Reuse the build directory across configurations.
            if (
                cmake -B "$BUILD_DIR" \
                    -DQPP_ENABLE_TESTING=ON \
                    "${MATLAB_OPTS[@]}" \
                    -DQPP_IDX="$idx" \
                    -DQPP_BIGINT="$bigint" \
                    -DQPP_FP="$fp" \
                    -DCMAKE_COLOR_DIAGNOSTICS=OFF &&
                    cmake --build "$BUILD_DIR" \
                        --target unit_tests -j"$JOBS" &&
                    "./$BUILD_DIR/unit_tests/unit_tests" \
                        --gtest_color=no
            ) 2>&1 | tee "$log"; then
                success=true
            else
                success=false
            fi

            # Extract compiler, CMake, and unit test diagnostics with surrounding
            # context, preserving their original order
            grep -E -B 2 -A 10 \
                'error:|warning:|fatal error:|Failure|\[ *FAILED *\]|CMake (Warning|Error)|undefined reference|Undefined symbols|Assertion failed' \
                "$log" >"$diagnostics" || true

            # Fall back to the last 50 log lines if the configuration failed
            # and no diagnostics were found
            if [[ "$success" == false && ! -s "$diagnostics" ]]; then
                tail -n 50 "$log" >"$diagnostics"
            fi

            # Display diagnostics if any were generated
            if [[ -s "$diagnostics" ]]; then
                with_diagnostics=$((with_diagnostics + 1))

                echo
                echo "============================================================"
                echo "DIAGNOSTICS: $config"
                echo "============================================================"

                cat "$diagnostics"
            fi

            if [[ "$success" == true ]]; then
                passed=$((passed + 1))
                echo "PASSED: $config"
            else
                echo "FAILED: $config"

                # Report progress and terminate at the first failure
                echo
                echo "============================================================"
                echo "TEST SUMMARY"
                echo "============================================================"
                echo "Total configurations: $total"
                echo "Passed:               $passed"
                echo "Failed:               1"
                echo "Remaining:            $((total - current))"
                echo "With diagnostics:     $with_diagnostics"
                echo
                echo "Failed configuration: $config"
                echo "Complete log:         $log"
                echo "Diagnostics:          $diagnostics"

                exit 1
            fi
        done
    done
done

# All configurations completed successfully
echo
echo "============================================================"
echo "ALL CONFIGURATIONS PASSED ($passed/$total)"
echo "============================================================"
echo "Total configurations: $total"
echo "Passed:               $passed"
echo "Failed:               0"
echo "With diagnostics:     $with_diagnostics"
echo
echo "Logs and diagnostics: $LOG_DIR"
