#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
SRC=brca1_onset_abc/cpp/current/src
CXX=${CXX:-g++}
STD_FLAG="-std=c++20"
if ! "$CXX" -std=c++20 -E -x c++ /dev/null >/dev/null 2>&1; then
    STD_FLAG="-std=c++2a"
fi
"$CXX" "$STD_FLAG" -O3 -march=native -flto -DNDEBUG -fopenmp -I "$SRC" turnover.cpp $(find "$SRC/domain" -name '*.cpp' | sort) "$SRC/application/simulation/Simulation.cpp" "$SRC/application/simulation/PopulationTracker.cpp" "$SRC/application/bootstrapping/BootstrappingMetrics.cpp" -o turnover
./turnover test

