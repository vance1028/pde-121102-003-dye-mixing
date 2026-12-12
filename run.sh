#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build

CXX=${CXX:-clang++-14}
CXXFLAGS="-std=c++17 -O2 -Wall -Wextra"

build_bench() {
    $CXX $CXXFLAGS -pthread -Isolver -o build/bench \
        solver/bench.cpp solver/bench_main.cpp solver/mix.cpp
}
build_reference() {
    $CXX $CXXFLAGS -Isolver -o build/reference solver/reference_check.cpp solver/mix.cpp
}

case "${1:-}" in
    reference)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        build_reference
        # 256x96 / 300 steps: required-grid error and mass drift.
        build/reference "samples/reference-$mode.csv" 256 96 300
        ;;
    converge)
        # Three successively refined grid/time levels: trend must be monotone.
        build_reference
        for mode in normal boundary; do
            echo "== $mode =="
            build/reference "samples/reference-$mode.csv" --converge
        done
        ;;
    bench)
        # Two-plan review: 256x96 grid, 300 steps, three diffusivity candidates,
        # baseline + the two extra-feed alternatives, two worker threads.
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        build_bench
        BENCH_THREADS=${BENCH_THREADS:-2} build/bench samples/scenarios.csv "$mode"
        ;;
    asan)
        $CXX -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer \
            -fno-pie -no-pie -pthread -Isolver \
            -o build/bench-asan solver/bench.cpp solver/bench_main.cpp solver/mix.cpp
        $CXX -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer \
            -fno-pie -no-pie -Isolver -o build/reference-asan \
            solver/reference_check.cpp solver/mix.cpp
        for mode in normal boundary; do
            ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 build/bench-asan \
                samples/scenarios.csv "$mode" >/dev/null
        done
        ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 build/reference-asan \
            samples/reference-normal.csv 256 96 300 >/dev/null
        ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 build/reference-asan \
            samples/reference-boundary.csv 256 96 300 >/dev/null
        # Keep the original analytic fixture under ASan as well.
        $CXX -std=c++17 -O1 -g -fsanitize=address -fno-omit-frame-pointer \
            -fno-pie -no-pie -o build/calendar-asan fixture/calibration.cpp
        ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 build/calendar-asan \
            samples/reference-normal.csv >/dev/null
        ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 build/calendar-asan \
            samples/reference-boundary.csv >/dev/null
        echo "asan=ok"
        ;;
    check)
        # Full acceptance run: reference error, convergence, both bench plans.
        sh run.sh reference normal
        sh run.sh reference boundary
        sh run.sh converge
        sh run.sh bench normal
        sh run.sh bench boundary
        ;;
    inputs)
        mode=${2:-normal}
        case "$mode" in normal|boundary) ;; *) exit 2 ;; esac
        ${CXX} -std=c++17 -O2 -Wall -Wextra -o build/case-input fixture/case_input.cpp
        build/case-input samples/scenarios.csv "$mode"
        ;;
    *) echo 'Usage: sh run.sh reference normal|boundary | converge | bench normal|boundary | inputs normal|boundary | asan | check' >&2; exit 2;;
esac
