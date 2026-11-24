#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
T=$STUDY/twoway/archive
mkdir -p /tmp/cs/honest /tmp/cs/round3
g++ -O3 -march=native -std=c++17 -o /tmp/cs/honest/sim $T/honest/sim.cpp -lpthread 2>&1 | grep -E "error|warning" | head -30
[ -x /tmp/cs/round3/sim ] || g++ -O3 -march=native -std=c++17 -o /tmp/cs/round3/sim $T/round3/sim.cpp -lpthread
ls -la /tmp/cs/honest/sim /tmp/cs/round3/sim
