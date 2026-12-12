#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Build combined_bt (always unless "check") and the untouched combined sim (if missing) into WSL /tmp/cs.
set -e
SC=$STUDY
mkdir -p /tmp/cs/combined_bt /tmp/cs/combined
B="g++ -O3 -march=native -std=c++17"
if [ "$1" != "check" ] || [ ! -x /tmp/cs/combined_bt/sim ]; then $B -o /tmp/cs/combined_bt/sim.new $SC/twoway/archive/combined_bt/sim.cpp -lpthread && mv /tmp/cs/combined_bt/sim.new /tmp/cs/combined_bt/sim; fi
[ -x /tmp/cs/combined/sim ] || { $B -o /tmp/cs/combined/sim.new $SC/twoway/archive/combined/sim.cpp -lpthread && mv /tmp/cs/combined/sim.new /tmp/cs/combined/sim; }
echo built
