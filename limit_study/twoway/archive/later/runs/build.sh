#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Build later/sim.cpp (and the untouched combined_bt/sim.cpp if missing) into WSL /tmp/cs/<name>/sim
set -e
SC=$STUDY
mkdir -p /tmp/cs/later /tmp/cs/combined_bt
B="g++ -O3 -march=native -std=c++17"
if [ "$1" != "check" ] || [ ! -x /tmp/cs/later/sim ]; then $B -o /tmp/cs/later/sim.new $SC/twoway/archive/later/sim.cpp -lpthread && mv /tmp/cs/later/sim.new /tmp/cs/later/sim; fi
[ -x /tmp/cs/combined_bt/sim ] || { $B -o /tmp/cs/combined_bt/sim.new $SC/twoway/archive/combined_bt/sim.cpp -lpthread && mv /tmp/cs/combined_bt/sim.new /tmp/cs/combined_bt/sim; }
echo built
