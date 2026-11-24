#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Build r1sw (always) and combined_bt (if missing) into WSL /tmp/cs.
set -e
SC=$STUDY
mkdir -p /tmp/cs/r1sw /tmp/cs/combined_bt
B="g++ -O3 -march=native -std=c++17"
if [ "$1" != "check" ] || [ ! -x /tmp/cs/r1sw/sim ]; then $B -o /tmp/cs/r1sw/sim.new $SC/twoway/archive/r1sw/sim.cpp -lpthread || { echo BUILD FAILED; exit 1; }; mv /tmp/cs/r1sw/sim.new /tmp/cs/r1sw/sim; fi
[ -x /tmp/cs/combined_bt/sim ] || { $B -o /tmp/cs/combined_bt/sim.new $SC/twoway/archive/combined_bt/sim.cpp -lpthread && mv /tmp/cs/combined_bt/sim.new /tmp/cs/combined_bt/sim; }
echo built
