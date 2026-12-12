#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Build firstmsg (always unless "check") and combined_bt (if missing) into WSL /tmp/cs.
set -e
SC=$STUDY
mkdir -p /tmp/cs/firstmsg /tmp/cs/combined_bt
B="g++ -O3 -march=native -std=c++17"
if [ "$1" != "check" ] || [ ! -x /tmp/cs/firstmsg/sim ]; then $B -o /tmp/cs/firstmsg/sim.new $SC/twoway/archive/firstmsg/sim.cpp -lpthread && mv /tmp/cs/firstmsg/sim.new /tmp/cs/firstmsg/sim; fi
[ -x /tmp/cs/combined_bt/sim ] || { $B -o /tmp/cs/combined_bt/sim.new $SC/twoway/archive/combined_bt/sim.cpp -lpthread && mv /tmp/cs/combined_bt/sim.new /tmp/cs/combined_bt/sim; }
echo built
