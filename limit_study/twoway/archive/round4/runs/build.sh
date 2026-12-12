#!/bin/bash
STUDY="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)"   # the limit_study folder, found from where this file is
# builds round4 sim and reference binaries (round3, irregular, honest) into /tmp/cs/round4
D=$STUDY/twoway/archive
O=/tmp/cs/round4
mkdir -p $O
build() { if [ ! -x $O/$1 ] || [ "$3" = force ]; then g++ -O3 -march=native -std=c++17 -o $O/$1 $2 -lpthread 2>&1 | grep -E 'error|warning: unused' | head -30; fi; ls -la $O/$1; }
build sim $D/round4/sim.cpp $1
build r3 $D/round3/sim.cpp
build irr $D/irregular/sim.cpp
build hon $D/honest/sim.cpp
