#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
T=$STUDY/twoway/archive
B=/tmp/cs/irregular
mkdir -p $B
g++ -O3 -march=native -std=c++17 -o $B/sim $T/irregular/sim.cpp -lpthread 2>&1 | grep -E "error|warning: unused" | head -20
[ -x $B/r3 ] || g++ -O3 -march=native -std=c++17 -o $B/r3 $T/round3/sim.cpp -lpthread
ls -la $B
