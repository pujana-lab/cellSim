#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
SRC=brca1_onset_abc/cpp/current/src
CXX=${CXX:-g++}
"$CXX" -std=c++20 -O3 -march=native -flto -DNDEBUG -fopenmp -I "$SRC" turnover.cpp $(find "$SRC/domain" -name '*.cpp' | sort) "$SRC/application/simulation/Simulation.cpp" "$SRC/application/simulation/PopulationTracker.cpp" "$SRC/application/bootstrapping/BootstrappingMetrics.cpp" -o turnover
./turnover test

