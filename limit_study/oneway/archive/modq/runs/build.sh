#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# build msim (and the reference sc_sim) into /tmp/cs/modq if missing; BIN=... to choose name
D=$STUDY
BIN=${BIN:-/tmp/cs/modq/msim}
mkdir -p /tmp/cs/modq
if [ ! -x $BIN ]; then
  g++ -O3 -march=native -std=c++17 -Wall -o $BIN $D/oneway/archive/modq/msim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
fi
if [ ! -x /tmp/cs/modq/sc_sim ]; then
  g++ -O3 -march=native -std=c++17 -o /tmp/cs/modq/sc_sim $D/../sc_study/sc_sim.cpp -lpthread || { echo BUILD_FAIL; exit 1; }
fi
