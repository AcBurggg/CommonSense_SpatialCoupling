#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# Build the combined sim (always), and the two parents + the untouched baseline if missing
# (WSL wipes /tmp on restart). Binaries go to WSL /tmp/cs/<name>/sim.
set -e
SC=$STUDY
mkdir -p /tmp/cs/combined /tmp/cs/costlayer /tmp/cs/jointdec /tmp/cs/bidir
B="g++ -O3 -march=native -std=c++17"
if [ "$1" != "parents" ]; then $B -o /tmp/cs/combined/sim $SC/twoway/archive/combined/sim.cpp -lpthread; fi
[ -x /tmp/cs/costlayer/sim ] || $B -o /tmp/cs/costlayer/sim $SC/twoway/archive/costlayer/sim.cpp -lpthread
[ -x /tmp/cs/jointdec/sim ] || $B -o /tmp/cs/jointdec/sim $SC/twoway/archive/jointdec/sim.cpp -lpthread
[ -x /tmp/cs/bidir/sim ] || $B -o /tmp/cs/bidir/sim $SC/../sc_study/bidir_sim.cpp -lpthread
[ -x /tmp/cs/combined/sim ] || $B -o /tmp/cs/combined/sim $SC/twoway/archive/combined/sim.cpp -lpthread
echo built
