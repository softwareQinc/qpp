#!/usr/bin/env bash

# Quantum++ numeric type configuration tests
#
# Builds Quantum++ and runs the unit tests for all supported combinations
# of index, big integer, and floating-point types (96 configurations).
#
# Run from the Quantum++ repository root:
#
#   ./unit_tests/test_numeric_types.sh
#   JOBS=8 ./unit_tests/test_numeric_types.sh
#
# The script stops at the first failing configuration and saves the complete
# build and test output, along with extracted compiler and test diagnostics.

set -euo pipefail

# Configuration (single compilation job by default)
BUILD_DIR="build"
LOG_DIR="test_types_logs"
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

# Create the directory for build and test logs
mkdir -p "$LOG_DIR"

# Initialize configuration counters
total=$((${#IDX_TYPES[@]} * ${#BIGINT_TYPES[@]} * ${#FP_TYPES[@]}))
current=0
passed=0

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
                    -DQPP_IDX="$idx" \
                    -DQPP_BIGINT="$bigint" \
                    -DQPP_FP="$fp" \
                    -DCMAKE_CXX_FLAGS="-ferror-limit=0" \
                    -DCMAKE_COLOR_DIAGNOSTICS=OFF &&
                    cmake --build "$BUILD_DIR" \
                        --target unit_tests -j"$JOBS" &&
                    "./$BUILD_DIR/unit_tests/unit_tests" \
                        --gtest_color=no
            ) 2>&1 | tee "$log"; then
                passed=$((passed + 1))
                echo "PASSED: $config"
            else
                echo "FAILED: $config"

                # Extract and deduplicate compiler warnings, errors,
                # and unit test failures for easier inspection
                grep -E 'error:|warning:|Failure|\[ *FAILED *\]' "$log" |
                    sort -u >"$diagnostics" || true

                echo
                echo "============================================================"
                echo "DIAGNOSTICS"
                echo "============================================================"

                cat "$diagnostics"

                # Report progress and terminate at the first failure
                echo
                echo "============================================================"
                echo "TEST SUMMARY"
                echo "============================================================"
                echo "Total configurations: $total"
                echo "Passed:               $passed"
                echo "Failed:               1"
                echo "Remaining:            $((total - current))"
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
